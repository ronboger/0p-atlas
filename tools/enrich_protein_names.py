#!/usr/bin/env python3
"""Build an offline protein title and alias TSV from InterPro and PGAP hits."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import mmap
import re
import sqlite3
import struct
import time
from array import array
from collections import Counter, defaultdict
from contextlib import closing, nullcontext
from dataclasses import dataclass
from functools import lru_cache
from math import inf
from pathlib import Path

HEADER = "dom_id\tuniprot\ttitle\tgene\taliases\tsource\n"
MAX_ALIASES = 350
SPOT_CHECKS = (
    "B5W0T1", "D6XY15", "A0A838RR12", "A0A0P9E2G0", "U2UMQ6",
    "Q99ZW2", "A0A7C5SD50", "A0A5M4D410", "P04637",
)
NO_RANK = 7
PGAP_RANK = {"exception": 1, "equivalog": 2, "subfamily": 3, "superfamily": 5, "domain": 5}
GENERIC = re.compile(
    r"\b(?:(?:DUF|UPF)(?:\d+[A-Z]?)?|uncharacteri[sz]ed|hypothetical|"
    r"unknown function)\b|"
    r"^(?:(?:unknown|predicted|putative|conserved|domain[- ]containing) )*protein$|"
    r"^(?:unnamed protein product|unknown|domain)$",
    re.IGNORECASE,
)
DOMAIN_CONTAINING = re.compile(r"\bdomain[- ]containing\b", re.IGNORECASE)
GENE_SEPARATOR = re.compile(r"[\s,;|]+")
TITLE_TOKEN = re.compile(r"\w+")


def clean(value: str) -> str:
    return " ".join(value.split())


def format_title(value: str) -> str:
    value = clean(value)
    # A lowercase first letter followed by a capital or digit is part of a
    # biological name such as tRNA, dUTP, cAMP, or p53.
    if not value or not value[0].islower():
        return value
    if len(value) > 1 and (value[1].isupper() or value[1].isdigit()):
        return value
    if value.startswith(("dsRNA", "ssDNA", "ssRNA", "dsDNA")):
        return value
    return value[0].upper() + value[1:]


def is_generic(value: str) -> bool:
    return not value or GENERIC.search(value) is not None


def unversioned(accession: bytes) -> bytes:
    head, dot, tail = accession.rpartition(b".")
    return head if dot and tail.isdigit() else accession


def open_input(path: Path):
    return gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")


def hit_lines(handle):
    # Split input in chunks to avoid calling the gzip reader for every hit.
    while chunk := handle.read(1024 * 1024):
        if not chunk.endswith(b"\n"):
            chunk += handle.readline()
        yield from chunk.splitlines()


def read_meta(path: Path) -> tuple[list[bytes], dict[bytes, int]]:
    name_field = struct.Struct("<IH")
    with path.open("rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as data:
        if len(data) < 64 or data[:6] != b"0PDBv4":
            raise ValueError(f"{path}: expected a 0PDBv4 metadata file")
        _, n, _, _, _, _, _, hash_cap, names_bytes = struct.unpack_from("<8sIIIIQIIQ", data)
        names_start = 64 + n * 32 + hash_cap * 8
        if names_start + names_bytes > len(data):
            raise ValueError(f"{path}: truncated metadata file")
        names = []
        for offset in range(72, 64 + n * 32, 32):
            name_off, name_len = name_field.unpack_from(data, offset)
            if name_off + name_len > names_bytes:
                raise ValueError(f"{path}: invalid metadata name offset")
            start = names_start + name_off
            names.append(data[start:start + name_len].upper())
    return names, {accession: dom_id for dom_id, accession in enumerate(names)}


@dataclass(eq=False, slots=True)
class InterProEntry:
    accession: str
    name: str
    depth: int
    rank: int
    alias_priority: int
    domain_containing: bool


@dataclass(eq=False, slots=True)
class PgapEntry:
    accession: str
    title: str
    label: str
    symbols: tuple[str, ...]
    synonyms: tuple[str, ...]
    rank: int


def read_interpro(path: Path, tree: Path) -> dict[bytes, InterProEntry]:
    depths = {}
    with open_input(tree) as handle:
        for line in handle:
            entry = line.lstrip(b"-")
            accession = entry.partition(b"::")[0]
            if accession.startswith(b"IPR"):
                depth = (len(line) - len(entry)) // 2
                depths[accession] = max(depth, depths.get(accession, 0))

    entries = {}
    with open_input(path) as handle:
        if handle.readline().rstrip() != b"ENTRY_AC\tENTRY_TYPE\tENTRY_NAME":
            raise ValueError(f"{path}: expected the InterPro entry.list header")
        for line in handle:
            accession, kind, name = line.rstrip(b"\r\n").split(b"\t", 2)
            title = format_title(name.decode())
            priority = 0 if kind == b"Family" else 1 if kind == b"Domain" else 2
            rank = NO_RANK
            if priority < 2 and not is_generic(title):
                rank = 4 if priority == 0 else 6
            entries[accession] = InterProEntry(
                accession.decode(), title, depths.get(accession, 0), rank, priority,
                DOMAIN_CONTAINING.search(title) is not None,
            )
    return entries


def gene_names(value: str) -> tuple[str, ...]:
    return tuple(filter(None, GENE_SEPARATOR.split(value)))


def read_pgap(path: Path) -> dict[bytes, tuple[PgapEntry, ...]]:
    by_accession = defaultdict(list)
    required = {
        "#ncbi_accession", "source_identifier", "family_type", "for_naming",
        "product_name", "label", "gene_symbol", "gene_synonyms",
    }
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if required.difference(rows.fieldnames or ()):
            raise ValueError(f"{path}: missing PGAP columns {sorted(required.difference(rows.fieldnames or ()))}")
        for row in rows:
            accession = unversioned(row["#ncbi_accession"].strip().encode())
            source = unversioned(row["source_identifier"].strip().encode())
            title = format_title(row["product_name"])
            rank = PGAP_RANK.get(row["family_type"].strip(), NO_RANK)
            if (row["for_naming"].strip() != "Y" or is_generic(title)
                    or (rank == 3 and DOMAIN_CONTAINING.search(title))):
                rank = NO_RANK
            entry = PgapEntry(
                accession.decode(), title, clean(row["label"].replace("_", " ")),
                gene_names(row["gene_symbol"]), gene_names(row["gene_synonyms"]), rank,
            )
            by_accession[accession].append(entry)
            if source and source not in (accession, b"-"):
                by_accession[source].append(entry)
    return {accession: tuple(entries) for accession, entries in by_accession.items()}


class HitIndex:
    """Linked lists of 12-byte hit records addressed by dom_id.

    Each record points at an interned signature and retains the span or a
    reference to a tblout score. Zero is the end-of-list sentinel.
    """

    def __init__(self, n: int):
        self.heads = array("I", [0]) * n
        self.links = array("I", [0])
        self.signatures = array("I", [0])
        self.positions = array("i", [0])
        self.catalog: list[tuple[InterProEntry | None, tuple[PgapEntry, ...], str]] = []
        self.evalues = array("d")
        self.scores = array("d")

    def add(self, dom_id: int, signature: int, position: int) -> None:
        self.links.append(self.heads[dom_id])
        self.heads[dom_id] = len(self.links) - 1
        self.signatures.append(signature)
        self.positions.append(position)

    def add_protein2ipr(self, path: Path, dom_ids, interpro, pgap) -> None:
        signature_ids = {}
        previous_acc, dom_id = None, None
        with open_input(path) as handle:
            for line in hit_lines(handle):
                accession, ipr_acc, name, db_acc, start, end = line.split(b"\t", 5)
                if accession != previous_acc:
                    previous_acc, dom_id = accession, dom_ids.get(accession)
                if dom_id is None:
                    continue

                key = (ipr_acc, db_acc)
                signature = signature_ids.get(key)
                if signature is None:
                    ipr = interpro.get(ipr_acc)
                    if ipr is None and ipr_acc.startswith(b"IPR"):
                        # A newer member hit can refer to an entry absent from entry.list.
                        ipr = InterProEntry(ipr_acc.decode(), format_title(name.decode()), 0, NO_RANK, 2, False)
                        interpro[ipr_acc] = ipr
                    db_key = unversioned(db_acc)
                    pgap_hits = pgap.get(db_key, ())
                    if ipr is None and not pgap_hits:
                        continue
                    signature = signature_ids[key] = len(self.catalog)
                    self.catalog.append((ipr, pgap_hits, db_key.decode() if db_key != b"-" else ""))
                span = int(end) - int(start)
                self.add(dom_id, signature, span if span >= 0 else 0)

    def add_tblout(self, paths: list[Path], dom_ids, pgap) -> None:
        signature_ids = {}
        for path in paths:
            with open_input(path) as handle:
                for line in handle:
                    line = line.strip()
                    if not line or line.startswith(b"#"):
                        continue
                    fields = line.split()
                    dom_id = dom_ids.get(fields[0])
                    if dom_id is None:
                        continue
                    if len(fields) == 4:
                        _, hmm_acc, evalue, score = fields
                        hmm_name = hmm_acc
                    elif len(fields) >= 6:
                        _, _, hmm_name, hmm_acc, evalue, score = fields[:6]
                    else:
                        raise ValueError(f"{path}: expected a four-column TSV or HMMER tblout")
                    key = unversioned(hmm_acc)
                    pgap_hits = pgap.get(key) or pgap.get(unversioned(hmm_name))
                    if not pgap_hits:
                        continue
                    signature = signature_ids.get(pgap_hits)
                    if signature is None:
                        signature = signature_ids[pgap_hits] = len(self.catalog)
                        self.catalog.append((None, pgap_hits, ""))
                    self.evalues.append(float(evalue))
                    self.scores.append(float(score))
                    self.add(dom_id, signature, -len(self.evalues))

    def collect(self, hit: int):
        links, signatures, positions = self.links, self.signatures, self.positions
        catalog = self.catalog
        ipr_spans = {}
        pgap_quality = {}
        member_ids = set()
        from_tblout = False
        while hit:
            ipr, pgap_hits, member = catalog[signatures[hit]]
            position = positions[hit]
            if ipr is not None and position > ipr_spans.get(ipr, -1):
                ipr_spans[ipr] = position
            if pgap_hits:
                if position < 0:
                    from_tblout = True
                    quality = (self.evalues[-position - 1], -self.scores[-position - 1], 0)
                else:
                    quality = (inf, 0, -position)
                for entry in pgap_hits:
                    previous = pgap_quality.get(entry)
                    if previous is None or quality < previous:
                        pgap_quality[entry] = quality
            if member:
                member_ids.add(member)
            hit = links[hit]
        return ipr_spans, pgap_quality, member_ids, from_tblout


def choose_names(ipr_spans, pgap_quality, member_ids):
    ipr_hits = sorted(ipr_spans, key=lambda entry: (
        entry.rank, entry.alias_priority, entry.domain_containing, -entry.depth,
        -ipr_spans[entry], entry.accession,
    ))
    pgap_hits = sorted(pgap_quality, key=lambda entry: (entry.rank, pgap_quality[entry], entry.accession))
    title, gene, source, rank = "", "", "interpro", NO_RANK
    if ipr_hits and ipr_hits[0].rank < rank:
        entry = ipr_hits[0]
        title, rank = entry.name, entry.rank
        source = "interpro" if rank == 4 else "interpro_domain"
    if pgap_hits and pgap_hits[0].rank < rank:
        entry = pgap_hits[0]
        title, rank = entry.title, entry.rank
        source = "pgap" if rank <= 2 else "pgap_family"
        if rank <= 3 and entry.symbols:
            gene = entry.symbols[0]

    aliases = format_aliases(title, tuple(pgap_hits), tuple(ipr_hits), tuple(sorted(member_ids)))
    return title, gene, aliases, source, rank


@lru_cache(maxsize=8192)
def format_aliases(title, pgap_hits, ipr_hits, member_ids):
    # Proteins sharing the same ordered annotations also share the rendered aliases.
    aliases = []
    seen = {title.casefold()}
    remaining = MAX_ALIASES

    def add(name: str) -> None:
        nonlocal remaining
        cost = len(name) + (3 if aliases else 0)
        if name and cost <= remaining:
            key = name.casefold()
            if key not in seen:
                seen.add(key)
                aliases.append(name)
                remaining -= cost

    if pgap_hits:
        title_words = set(TITLE_TOKEN.findall(title.casefold()))
        for entry in pgap_hits:
            for symbol in (*entry.symbols, *entry.synonyms):
                if symbol.casefold() not in title_words:
                    add(symbol)
            add(entry.label)
            add(entry.title)
    for entry in ipr_hits:
        add(entry.name)
    for entry in pgap_hits:
        add(entry.accession)
    for entry in ipr_hits:
        add(entry.accession)
    for accession in member_ids:
        add(accession)
    return " | ".join(aliases)


class Audit:
    def __init__(self, connection, dom_ids):
        self.records = iter(connection.execute("SELECT dom_id, title FROM proteins ORDER BY dom_id"))
        self.current = next(self.records, None)
        self.spot_checks = []
        self.spots_by_id = {}
        self.n_generic_before = 0
        self.n_generic_to_specific = 0
        self.n_missing_to_specific = 0
        for accession in SPOT_CHECKS:
            dom_id = dom_ids.get(accession.encode())
            before = connection.execute(
                "SELECT title, gene, source FROM proteins WHERE dom_id = ?", (dom_id,),
            ).fetchone()
            spot = {
                "uniprot": accession, "dom_id": dom_id,
                "before": dict(zip(("title", "gene", "source"), before)) if before else None,
                "after": None,
            }
            self.spot_checks.append(spot)
            if dom_id is not None:
                self.spots_by_id[dom_id] = spot

    def observe(self, dom_id, title, gene, aliases, source):
        while self.current is not None and self.current[0] < dom_id:
            self.current = next(self.records, None)
        if self.current is not None and self.current[0] == dom_id:
            if is_generic(self.current[1] or ""):
                self.n_generic_before += 1
                self.n_generic_to_specific += bool(title)
        elif title:
            self.n_missing_to_specific += 1
        spot = self.spots_by_id.get(dom_id)
        if spot is not None:
            spot["after"] = {"title": title, "gene": gene, "aliases": aliases, "source": source}

    def summary(self):
        return {
            "n_generic_before": self.n_generic_before,
            "n_generic_to_specific": self.n_generic_to_specific,
            "n_missing_to_specific": self.n_missing_to_specific,
            "spot_checks": self.spot_checks,
        }


def write_rows(path: Path, names, hits: HitIndex, audit: Audit | None) -> dict:
    counts = dict.fromkeys((
        "n_ipr_matched", "n_pgap_matched", "n_tblout_matched", "n_rows_written",
        "n_with_title", "n_with_aliases_only",
    ), 0)
    by_source = Counter()
    by_rank_tier = Counter()
    output = (gzip.open(path, "wt", encoding="utf-8", newline="", compresslevel=1)
              if path.suffix == ".gz" else path.open("w", encoding="utf-8", newline=""))
    with output:
        output.write(HEADER)
        for dom_id, head in enumerate(hits.heads):
            if not head:
                continue
            ipr, pgap, members, tblout = hits.collect(head)
            title, gene, aliases, source, rank = choose_names(ipr, pgap, members)
            counts["n_ipr_matched"] += bool(ipr)
            counts["n_pgap_matched"] += bool(pgap)
            counts["n_tblout_matched"] += tblout
            counts["n_rows_written"] += 1
            counts["n_with_title"] += bool(title)
            counts["n_with_aliases_only"] += bool(aliases and not title)
            by_source[source] += 1
            if title:
                by_rank_tier[str(rank)] += 1
            if audit is not None:
                audit.observe(dom_id, title, gene, aliases, source)
            output.write(f"{dom_id}\t{names[dom_id].decode()}\t{title}\t{gene}\t{aliases}\t{source}\n")
    return {**counts, "by_source": dict(by_source), "by_rank_tier": dict(by_rank_tier)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("meta", "entry-list", "tree", "pgap-tsv", "protein2ipr", "out", "receipt"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--pgap-tblout", action="append", default=[], type=Path)
    parser.add_argument("--sqlite", type=Path, help="read-only SQLite metadata for the receipt audit")
    args = parser.parse_args(argv)

    inputs = {p.resolve() for p in (
        args.meta, args.entry_list, args.tree, args.pgap_tsv, args.protein2ipr, *args.pgap_tblout,
    )}
    if args.sqlite is not None:
        inputs.add(args.sqlite.resolve())
    outputs = {args.out.resolve(), args.receipt.resolve()}
    if len(outputs) != 2 or outputs & inputs:
        parser.error("--out and --receipt must be distinct from each other and from the inputs")

    started = time.perf_counter()
    names, dom_ids = read_meta(args.meta)
    ipr = read_interpro(args.entry_list, args.tree)
    pgap = read_pgap(args.pgap_tsv)
    hits = HitIndex(len(names))
    hits.add_protein2ipr(args.protein2ipr, dom_ids, ipr, pgap)
    hits.add_tblout(args.pgap_tblout, dom_ids, pgap)
    database = (closing(sqlite3.connect(args.sqlite.resolve().as_uri() + "?mode=ro", uri=True))
                if args.sqlite is not None else nullcontext())
    with database as connection:
        audit = Audit(connection, dom_ids) if connection is not None else None
        del dom_ids
        receipt = {"n_meta_proteins": len(names), **write_rows(args.out, names, hits, audit)}
        if audit is not None:
            receipt["before_after"] = audit.summary()
    receipt["elapsed_s"] = round(time.perf_counter() - started, 3)
    args.receipt.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
