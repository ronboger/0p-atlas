"""Offline tests for title selection, alias indexing and annotation imports."""
from __future__ import annotations

import gzip
import json
import sqlite3
import struct
import subprocess
import sys
from contextlib import closing
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import meta_index as meta


ISCB = "RNA-guided endonuclease IscB"
CAS9 = "CRISPR-associated endonuclease Cas9"
CAS13 = "Cas13an13 ancestral CRISPR-Cas13 ribonuclease"


class Base:
    accessions = ("B5W0T1", "D6XY15")
    N = len(accessions)

    def name(self, i):
        return self.accessions[i]

    def lookup(self, acc):
        return self.accessions.index(acc) if acc in self.accessions else None

    def prefix(self, pre, limit):
        return [i for i, acc in enumerate(self.accessions) if acc.startswith(pre)][:limit]


@pytest.fixture(autouse=True)
def isolate_index(monkeypatch, tmp_path):
    monkeypatch.delenv("AFDB_META_SQLITE", raising=False)
    for name in ("TAXONOMY_NPZ", "PROFILE_CACHE", "COMMUNITY_ANNOTATIONS"):
        monkeypatch.setattr(meta, name, tmp_path / name)
    monkeypatch.setattr(meta, "crispr_catalog", lambda: ({}, {}))


@pytest.fixture
def index(tmp_path):
    with closing(meta.MetaIndex(tmp_path, tmp_path, Base())) as index:
        yield index


@pytest.mark.parametrize("titles", [
    (None, "RRXRR domain-containing protein", "HNH endonuclease", ISCB + "-like", ISCB),
    ("Unknown", "HNH domain-containing protein", "Putative HNH nuclease YajD", CAS9),
    ("Putative uncharacterized protein", "DUF1234 domain-containing protein", "Nuclease", CAS13),
    ("Hypothetical protein", "Zinc finger protein", "Membrane protein", "Cellular tumor antigen p53"),
    ("UPF912", "Coiled-coil domain-containing protein", "Transcriptional regulator", "CRISPR-associated protein"),
    ("DUF42 protein", "HNH endonuclease", "IS200/IS605 family element RNA-guided endonuclease TnpB", ISCB),
])
def test_title_specificity_order(titles):
    scores = list(map(meta.title_specificity, titles))
    assert scores[0] == 0
    assert all(a < b for a, b in zip(scores, scores[1:]))


@pytest.mark.parametrize(("title", "source", "generic"), [
    (ISCB, "pgap", "HNH endonuclease"),
    (ISCB, "community", "Uncharacterized protein"),
    (CAS9, "curated", "RRXRR domain-containing protein"),
    (CAS13, "community", "HNH endonuclease"),
])
def test_specific_title_wins_in_both_directions(title, source, generic):
    assert meta.choose_best_title(title, source, generic, "uniprot") == (title, source)
    assert meta.choose_best_title(generic, "uniprot", title, source) == (title, source)


def test_authority_breaks_title_score_ties():
    assert meta.choose_best_title(ISCB, "curated", CAS9, "uniprot") == (ISCB, "curated")
    assert meta.choose_best_title(ISCB, "community", CAS9, "uniprot") == (CAS9, "uniprot")
    assert meta.choose_best_title(ISCB, "pgap", "Guided IscB", "pgap") == (ISCB, "pgap")
    assert meta.choose_best_title("3-oxoacyl-[acyl-carrier-protein] reductase", "scan",
                                  "SDR family oxidoreductase", "pgap_family") == (
        "3-oxoacyl-[acyl-carrier-protein] reductase", "scan")
    assert meta.choose_best_title("Glucose-inducible SAM-dependent methyltransferase Rrg1", "scan",
                                  "Lysine methyltransferase", "interpro") == (
        "Glucose-inducible SAM-dependent methyltransferase Rrg1", "scan")
    assert meta.choose_best_title("Target of nesh-SH3-like", "scan", "Fibronectin type III", "interpro_domain") == (
        "Target of nesh-SH3-like", "scan")
    assert meta.choose_best_title("Prolyl oligopeptidase family protein", "scan", "AB hydrolase", "interpro_domain") == (
        "Prolyl oligopeptidase family protein", "scan")
    assert meta.choose_best_title("Plexin-B1", "scan", "Plexin family", "interpro") == ("Plexin-B1", "scan")
    assert meta.choose_best_title("Ets2 repressor factor like 3", "scan", "ETS family", "interpro") == (
        "Ets2 repressor factor like 3", "scan")
    assert meta.choose_best_title("Uncharacterized protein", "scan", "Fibronectin type III", "interpro_domain") == (
        "Fibronectin type III", "interpro_domain")
    assert meta.choose_best_title("Kinase", "scan", ISCB, "unknown-source") == ("Kinase", "scan")
    assert meta._split_primary_and_aliases("Poly(ethylene terephthalate) hydrolase (PETase) (Other (long) name)") == (
        "Poly(ethylene terephthalate) hydrolase", ["PETase", "Other (long) name"])


def create_v1(db):
    with closing(sqlite3.connect(db)) as con, con:
        con.executescript("""
            CREATE TABLE proteins(dom_id INTEGER PRIMARY KEY, uniprot TEXT, title TEXT, gene TEXT,
                                  organism TEXT, function_note TEXT, source TEXT);
            CREATE TABLE taxa(taxid INTEGER PRIMARY KEY, name TEXT, common TEXT);
            CREATE TABLE kv(key TEXT PRIMARY KEY, value TEXT);
            INSERT INTO kv VALUES('schema_version', '1');
            CREATE VIRTUAL TABLE proteins_fts USING fts5(uniprot, title, gene, organism,
                                                        content='proteins', content_rowid='dom_id');
            CREATE TRIGGER proteins_ai AFTER INSERT ON proteins BEGIN
                INSERT INTO proteins_fts(rowid, uniprot, title, gene, organism)
                VALUES(new.dom_id, new.uniprot, new.title, new.gene, new.organism);
            END;
            CREATE TRIGGER proteins_ad AFTER DELETE ON proteins BEGIN
                INSERT INTO proteins_fts(proteins_fts, rowid, uniprot, title, gene, organism)
                VALUES('delete', old.dom_id, old.uniprot, old.title, old.gene, old.organism);
            END;
            CREATE TRIGGER proteins_au AFTER UPDATE ON proteins BEGIN
                INSERT INTO proteins_fts(proteins_fts, rowid, uniprot, title, gene, organism)
                VALUES('delete', old.dom_id, old.uniprot, old.title, old.gene, old.organism);
                INSERT INTO proteins_fts(rowid, uniprot, title, gene, organism)
                VALUES(new.dom_id, new.uniprot, new.title, new.gene, new.organism);
            END;
            INSERT INTO proteins VALUES(0, 'B5W0T1', 'HNH endonuclease', NULL, 'Bacterium', NULL, 'scan');
        """)


def test_v1_readonly_and_writable_migration(tmp_path, monkeypatch):
    db = tmp_path / "protein_meta.sqlite"
    create_v1(db)
    with monkeypatch.context() as patch:
        patch.setattr(meta.os, "access", lambda *args: False)
        with closing(meta.MetaIndex(tmp_path, tmp_path, Base())) as index:
            assert index.search("HNH endonuclease", allow_remote=False)[0]["dom_id"] == 0
            assert index._upsert([(0, "B5W0T1", ISCB, None, None, None, "pgap")]) == {}
            assert "aliases" not in meta._protein_columns(index.con)
            assert index.con.execute("SELECT value FROM kv WHERE key='schema_version'").fetchone() == ("1",)

    with closing(meta.MetaIndex(tmp_path, tmp_path, Base())) as index:
        assert index.con.execute("SELECT value FROM kv WHERE key='schema_version'").fetchone() == ("2",)
        assert index.search("HNH endonuclease", allow_remote=False)
        index._upsert([(0, "B5W0T1", ISCB + " (IscB nuclease)", "iscB", None, None, "pgap"),
                       (0, "B5W0T1", "Uncharacterized protein", None, None, None, "uniprot", "ISCB NUCLEASE")])
        title, source, aliases = index.con.execute("SELECT title, source, aliases FROM proteins").fetchone()
        assert (title, source) == (ISCB, "pgap")
        assert set(aliases.casefold().split(" | ")) == {"hnh endonuclease", "iscb nuclease"}
        for query in (ISCB, "HNH endonuclease", "IscB nuclease"):
            assert index.search(query, allow_remote=False)[0]["title"] == ISCB
        with index.con:
            index.con.execute("DELETE FROM proteins WHERE dom_id=0")
        assert not index.search("IscB nuclease", allow_remote=False)


def test_aliases_are_bounded_and_old_title_survives(index):
    index._upsert([(0, "B5W0T1", "RRXRR domain-containing protein", None, None, None, "scan"),
                   (0, "B5W0T1", ISCB, None, None, None, "pgap",
                    "DUF1200; " + "; ".join(f"Synonym number {i}" for i in range(100)))])
    aliases, = index.con.execute("SELECT aliases FROM proteins WHERE dom_id=0").fetchone()
    assert len(aliases) <= 400
    assert aliases.startswith("RRXRR domain-containing protein | ")
    assert index.search("RRXRR", allow_remote=False)[0]["title"] == ISCB
    assert index.search("DUF1200", allow_remote=False)[0]["title"] == ISCB


def test_fetch_uniprot_names_and_gene_aliases(index, monkeypatch):
    entry = {
        "proteinDescription": {
            "submissionNames": [{"fullName": {"value": "HNH endonuclease (HNH nuclease)"}}],
            "alternativeNames": [{"fullName": {"value": "RNA-guided endonuclease IscB-like"},
                                  "shortNames": [{"value": "AltNuclease"}]}],
        },
        "genes": [{"geneName": {"value": "iscB"}, "synonyms": [{"value": "geneAlias"}]}],
        "organism": {"scientificName": "Synthetic bacterium"},
        "uniProtKBCrossReferences": [
            {"database": "InterPro", "id": "IPR047693",
             "properties": [{"key": "EntryName", "value": "IscB_like_endonuclease"}]},
            {"database": "NCBIfam", "id": "NF040563",
             "properties": [{"key": "Description", "value": "RNA-guided_endonuclease_IscB"}]},
        ],
    }
    calls = []

    def fetch(url, timeout_s):
        assert timeout_s <= meta.REMOTE_TIMEOUT_S
        assert urlsplit(url).path.endswith("/B5W0T1.json")
        assert parse_qs(urlsplit(url).query)["fields"] == [
            "accession,protein_name,gene_names,organism_name,cc_function,xref_interpro,xref_ncbifam"]
        calls.append(url)
        return json.dumps(entry).encode()

    monkeypatch.setattr(index, "_http_get", fetch)
    result = index.fetch_uniprot_entry(0, "B5W0T1")
    assert result["title"] == ISCB and result["source"] == "pgap" and result["gene"] == "iscB"
    assert result["organism"] == "Synthetic bacterium"
    for alias in ("HNH nuclease", "HNH endonuclease", "AltNuclease", "geneAlias", "IscB like endonuclease"):
        assert index.search(alias, allow_remote=False)[0]["title"] == ISCB
    assert index.fetch_uniprot_entry(0, "B5W0T1") == result
    assert len(calls) == 1


def test_legacy_uniprot_record_refreshes_names(index, monkeypatch):
    with index.con:
        index.con.execute(
            "INSERT INTO proteins(dom_id, uniprot, title, gene, organism, function_note, source) VALUES(?,?,?,?,?,?,?)",
            (0, "B5W0T1", "HNH endonuclease (HNH nuclease)", "iscB", "Bacterium", "Existing note", "uniprot"),
        )
    monkeypatch.setattr(index, "_fetch_uniprot", lambda *_: None)
    fallback = index.fetch_uniprot_entry(0, "B5W0T1")
    assert fallback["function_note"] == "Existing note" and fallback["source"] == "uniprot"

    payload = {"uniProtKBCrossReferences": [
        {"database": "NCBIfam", "id": "NF040563", "properties": [{"key": "Description", "value": ISCB}]},
    ]}
    monkeypatch.setattr(index, "_fetch_uniprot", lambda *_: payload)
    result = index.fetch_uniprot_entry(0, "B5W0T1")
    assert result["title"] == ISCB and result["function_note"] == "Existing note" and result["source"] == "pgap"
    assert index.search("HNH endonuclease", allow_remote=False)[0]["title"] == ISCB
    monkeypatch.setattr(index, "_fetch_uniprot", lambda *_: pytest.fail("Already enriched"))
    assert index.fetch_uniprot_entry(0, "B5W0T1") == result


HEADER = "Entry\tProtein names\tGene Names (primary)\tOrganism\tNCBIfam\tInterPro\n"


@pytest.mark.parametrize("ncbifam", ["NF040563;", ""])
def test_remote_search_bridges_only_through_consensus(index, monkeypatch, ncbifam):
    index._upsert([(0, "B5W0T1", "HNH endonuclease", None, None, None, "scan")])
    direct = HEADER + "".join(
        f"A0AAP5MAG{i}\t{ISCB}\tiscB\tSynthetic bacterium\t{ncbifam}\tIPR047693;IPR000001;\n"
        for i in (7, 8)
    ) + "A0AAP5MAG9\tOther endonuclease\tother\tIscB\tNF000001;\tIPR000001;\n"
    followup = HEADER + "B5W0T1\tHNH endonuclease (Other nuclease)\t\tSynthetic bacterium\tNF040563;\tIPR047693;\n"
    calls = []

    def fetch(url, timeout_s):
        assert timeout_s <= meta.REMOTE_TIMEOUT_S
        params = parse_qs(urlsplit(url).query)
        assert {"xref_ncbifam", "xref_interpro"} <= set(params["fields"][0].split(","))
        query, = params["query"]
        calls.append(query)
        return (followup if query.startswith("xref:") else direct).encode()

    monkeypatch.setattr(index, "_http_get", fetch)
    hits = index.search("IscB")
    assert [(r["uniprot"], r["match_source"]) for r in hits] == [("B5W0T1", "uniprot_xref")]
    assert len(calls) == 2
    expected = "xref:ncbifam-NF040563" if ncbifam else "xref:interpro-IPR047693"
    assert calls[1] == expected + " AND (database:alphafolddb)"
    assert index.search("IscB", allow_remote=False)[0]["match_source"] == "fts"
    assert index.search("Other nuclease", allow_remote=False)[0]["uniprot"] == "B5W0T1"
    index.search("iscb")
    assert len(calls) == 2


def test_parenthetical_direct_hit_satisfies_limit_without_bridge(index, monkeypatch):
    body = HEADER + "".join(
        f"{acc}\tHNH endonuclease (IscB)\t\tBacterium\tNF040563;\tIPR047693;\n"
        for acc in ("B5W0T1", "A0AAP5MAG7")
    )
    calls = []

    def fetch(url, timeout_s):
        calls.append(url)
        return body.encode()

    monkeypatch.setattr(index, "_http_get", fetch)
    assert index.search("IscB", limit=1)[0]["match_source"] == "uniprot_remote"
    assert index.search("IscB", allow_remote=False)[0]["title"] == "HNH endonuclease"
    assert len(calls) == 1


def test_enrich_annotations_cli(tmp_path):
    db = tmp_path / "protein_meta.sqlite"
    create_v1(db)
    tsv = tmp_path / "annotations.tsv.gz"
    receipt = tmp_path / "receipt.json"
    catalog = tmp_path / "synthetic.meta"
    header = struct.pack("<8sIIIIQIIQ", b"0PDBv4", 1, 0, 0, 0, 0, 0, 0, 6).ljust(64, b"\x00")
    record = struct.pack("<QIHHIIII", 0, 0, 6, 0, 0, 0, 0, 0)
    catalog.write_bytes(header + record + b"B5W0T1")
    with gzip.open(tsv, "wt") as handle:
        handle.write("source\tgene\taliases\ttitle\tuniprot\tdom_id\n"
                     f"pgap\tiscB\tSynonym; synonym\t{ISCB}\tB5W0T1\t0\n"
                     "uniprot\t\tExtra alias | Synonym\tUncharacterized protein\tB5W0T1\t0\n")
    result = subprocess.run(
        [sys.executable, str(Path(meta.__file__)), "enrich-annotations", str(tsv),
         "--db", str(db), "--meta", str(catalog), "--receipt", str(receipt)],
        check=True, capture_output=True, text=True,
    )
    stats = json.loads(receipt.read_text())
    assert stats == json.loads(result.stdout)
    assert stats.pop("seconds") >= 0
    assert stats == {"rows_read": 2, "titles_upgraded": 1, "aliases_added": 3, "genes_added": 1,
                     "by_source": {"pgap": 1, "uniprot": 1}}
    with closing(meta.MetaIndex(tmp_path, tmp_path, Base())) as index:
        for query in ("Synonym", "Extra alias", ISCB, "HNH endonuclease"):
            assert index.search(query, allow_remote=False)[0]["title"] == ISCB
        index._upsert([(0, "B5W0T1", None, None, None, None, "pgap", "New alias")])
        assert index.search("New alias", allow_remote=False)[0]["title"] == ISCB


def test_enrich_rolls_back_rows_and_fts_on_invalid_input(index, tmp_path):
    index._upsert([(0, "B5W0T1", "HNH endonuclease", None, None, None, "scan")])
    tsv = tmp_path / "annotations.tsv"
    tsv.write_text("dom_id\tuniprot\ttitle\tgene\taliases\tsource\n"
                   f"0\tB5W0T1\t{ISCB}\t\t\tpgap\n"
                   "invalid\tD6XY15\tKinase\t\t\tpgap\n")
    with pytest.raises(ValueError, match="Invalid dom_id"):
        meta.enrich_annotations(tsv, index.db_path, batch_size=1)
    assert not index.search("IscB", allow_remote=False)
    assert index.search("HNH", allow_remote=False)[0]["title"] == "HNH endonuclease"
    index._upsert([(0, "B5W0T1", ISCB, None, None, None, "pgap")])
    assert index.search("IscB", allow_remote=False)[0]["title"] == ISCB
