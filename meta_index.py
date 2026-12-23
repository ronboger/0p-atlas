"""Biologist-facing metadata for the AFDB-2M atlas: taxonomy, titles, full-text search.

Standalone module (no server imports). `server.py` constructs one `MetaIndex(atlas_dir, pdb_dir, base)`
where `base` exposes `N`, `name(i)`, `lookup(acc)` and `prefix(pre, limit)`.

Data sources
  * RAM taxonomy (exact, 2,026,453 rows, dom_id order): afdb_2m_taxonomy.npz + NCBI names.dmp
  * SQLite + FTS5 cache at <atlas_dir>/protein_meta.sqlite, seeded from the continent profile cache,
    continent landmarks and a curated list; filled lazily from PDB headers (first 2048 bytes),
    UniProt REST (single selected protein / search fallback) and bulk `scan_pdb_titles` TSV output.

CLI
  python meta_index.py ingest TSV [--atlas-dir DIR]       bulk-import scan_pdb_titles output
  python meta_index.py enrich-continents [--atlas-dir DIR] add whole-continent taxonomy stats
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import sqlite3
import threading
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, wait
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from typing import Iterator

import numpy as np

SUPERKINGDOM_NAMES = {0: "Unknown", 1: "Bacteria", 2: "Archaea", 3: "Eukaryota", 4: "Viruses"}

TAXONOMY_NPZ = Path(os.environ.get("AFDB_TAXONOMY_NPZ", "/data/ron/afdb_phylo_atlas/meta/afdb_2m_taxonomy.npz"))
TAXDUMP_DIR = Path(os.environ.get("AFDB_TAXDUMP_DIR", "/data/ron/zerop_phylo_bench/taxdump"))
DEFAULT_ATLAS_DIR = Path(
    os.environ.get(
        "AFDB_ATLAS_DIR",
        str(Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect")) / "atlas_data"),
    )
)
PROFILE_CACHE = Path(os.environ.get("AFDB_PROFILE_CACHE", str(DEFAULT_ATLAS_DIR / "continent_profile_cache.json")))
DEFAULT_PDB_DIR = Path(os.environ.get("AFDB_PDB_DIR", "/data/ron/nsa_aligner/data/afdb_dalivec/pdb"))
CRISPR_SEEDS = Path(os.environ.get("AFDB_CRISPR_SEEDS", "/data/ron/afdb_phylo_atlas/analysis/crispr_dark/seeds_in_atlas.json"))
CAS13_PAIRS = Path(os.environ.get("AFDB_CAS13_PAIRS", str(DEFAULT_ATLAS_DIR / "cas13_pairs.tsv")))
CAS13_REFERENCES = ("A0A2M8UBK0", "A0A4R1YWY2")
CAS13_BENCHMARK_REFERENCES = ("A0A3S5XYX8", "A0A433PY02", "A0A089QDI9")
_CAS13_ALIASES = {"c2c2", "hepn"}
_CAS_ALIASES = {"cas9": "Cas9", "spcas9": "Cas9", "cas12": "Cas12/Cas14", "cpf1": "Cas12/Cas14"}
_CAS13_NOTE = "Cas13/HEPN structural homolog"

PDB_HEADER_BYTES = 2048
# PDBs live on an HDD raidz pool (~400 ms/file under load): 32 in-flight reads finish ~28/32 neighbours
# inside 0.6 s, 8 threads only ~6-12/32 (measured 2026-12-20).
PDB_IO_THREADS = int(os.environ.get("AFDB_META_IO_THREADS", "32"))
UNIPROT_REST = "https://rest.uniprot.org/uniprotkb"
USER_AGENT = "afdb-atlas-meta/1.0"
REMOTE_TTL_S = 600.0
REMOTE_FAIL_TTL_S = 60.0
REMOTE_WAIT_S = 0.15
REMOTE_TIMEOUT_S = 2.0
FUNCTION_NOTE_MAX = 320
SCHEMA_VERSION = "1"

COMMUNITY_ANNOTATIONS = Path(
    os.environ.get(
        "AFDB_COMMUNITY_ANNOTATIONS",
        str(Path(__file__).resolve().parent / "data" / "community_annotations.tsv"),
    )
)

# Higher rank wins when two sources disagree on title/organism.
SOURCE_RANK = {"uniprot": 6, "community": 5, "curated": 5, "uniprot_search": 4, "pdb": 3, "scan": 3,
               "annotation": 2, "profile": 2}
_ACC_RE = re.compile(r"^[A-Z0-9]{6,10}$")
_AF_ID_RE = re.compile(r"^AF-(.+?)-F\d+(?:-model_v\d+)?$", re.I)

# Curated iconic proteins; each is kept only if present in this database (verified via base.lookup).
# value = (title, gene, function_note)
CURATED = {
    "Q99ZW2": ("CRISPR-associated endonuclease Cas9", "cas9",
               "SpCas9: RNA-guided DNA endonuclease of the type II-A CRISPR-Cas system; with crRNA:tracrRNA it "
               "cleaves DNA next to an NGG PAM using its HNH and RuvC nuclease domains. The founding genome-editing enzyme."),
    "J7RUA5": ("CRISPR-associated endonuclease Cas9", "cas9", "SaCas9: compact type II-A Cas9 (NNGRRT PAM) used for AAV delivery."),
    "U2UMQ6": ("CRISPR-associated endonuclease Cas12a", "cas12a", "AsCas12a (Cpf1): single-RNA-guided type V-A DNA endonuclease with a TTTV PAM and staggered cuts."),
    "A0Q7Q2": ("CRISPR-associated endonuclease Cas12a", "cas12a", "FnCas12a (Cpf1): type V-A RNA-guided DNA endonuclease that also processes its own crRNA array."),
    "C7NBY4": ("CRISPR-associated endoribonuclease Cas13a", "cas13a", "LbuCas13a: type VI-A RNA-guided RNase; target binding activates HEPN collateral RNA cleavage (SHERLOCK diagnostics)."),
    "P0DOC6": ("CRISPR-associated endoribonuclease Cas13a", "cas13a", "LshCas13a (C2c2): type VI-A RNA-guided, HEPN-dependent RNase with collateral activity."),
    "U2PSH1": ("CRISPR-associated endoribonuclease Cas13a", "cas13a", "LwaCas13a: type VI-A RNA-targeting effector used for RNA knockdown and detection."),
    "P04637": ("Cellular tumor antigen p53", "TP53", "Tumor suppressor transcription factor that induces cell-cycle arrest or apoptosis after DNA damage; the most frequently mutated gene in human cancer."),
    "P38398": ("Breast cancer type 1 susceptibility protein", "BRCA1", "E3 ubiquitin ligase that maintains genome stability through homologous-recombination DNA repair."),
    "P00533": ("Epidermal growth factor receptor", "EGFR", "Receptor tyrosine kinase for EGF-family ligands; drives proliferation signalling and is a major cancer drug target."),
    "P01116": ("GTPase KRas", "KRAS", "Small GTPase relaying growth-factor signals to MAPK; frequently mutated oncogene."),
    "P69905": ("Hemoglobin subunit alpha", "HBA1", "Oxygen-transporting globin of adult hemoglobin."),
    "P68871": ("Hemoglobin subunit beta", "HBB", "Oxygen-transporting globin of adult hemoglobin; sickle-cell mutation E6V."),
    "P01308": ("Insulin", "INS", "Peptide hormone that lowers blood glucose by promoting cellular glucose uptake."),
    "P13569": ("Cystic fibrosis transmembrane conductance regulator", "CFTR", "ATP-gated ABC-family chloride channel; mutated in cystic fibrosis."),
    "P0CG48": ("Polyubiquitin-C", "UBC", "Source of ubiquitin, the protein tag for proteasomal degradation and signalling."),
    "P60709": ("Actin, cytoplasmic 1", "ACTB", "Cytoskeletal beta-actin forming microfilaments for cell shape and motility."),
    "P42212": ("Green fluorescent protein", "GFP", "Aequorea victoria GFP: beta-barrel fluorescent protein with an autocatalytic chromophore; the standard biological reporter."),
    "P08659": ("Luciferin 4-monooxygenase", "luc", "Firefly luciferase: ATP-dependent oxidation of luciferin produces light; standard reporter enzyme."),
    "P00698": ("Lysozyme C", "LYZ", "Hen egg-white lysozyme: hydrolyses bacterial peptidoglycan; classic model enzyme."),
    "P19821": ("DNA polymerase I, thermostable", "polA", "Taq polymerase: thermostable DNA polymerase that made PCR practical."),
    "P0A7G6": ("Protein RecA", "recA", "E. coli RecA: ATP-dependent DNA strand exchange in homologous recombination and SOS response."),
    "P03023": ("Lactose operon repressor", "lacI", "LacI: allosteric transcription repressor of the lac operon, the classic gene-regulation model."),
    "P00722": ("Beta-galactosidase", "lacZ", "LacZ: hydrolyses lactose; widely used reporter enzyme."),
    "A0A0K8P6T7": ("Poly(ethylene terephthalate) hydrolase", "ISF6_4831", "IsPETase from Ideonella sakaiensis: hydrolyses PET plastic to MHET."),
    "P00720": ("Endolysin", "E", "T4 lysozyme: phage endolysin, a workhorse of protein-folding studies."),
    "P0ABH9": ("ATP-dependent Clp protease ATP-binding subunit ClpA", "clpA", "AAA+ unfoldase that feeds substrates into the ClpP peptidase."),
    "P0A6F5": ("Chaperonin GroEL", "groL", "GroEL: barrel-shaped chaperonin that encapsulates and folds client proteins with GroES."),
    "P0A9P0": ("Dihydrolipoyl dehydrogenase", "lpdA", "E3 component of pyruvate and 2-oxoglutarate dehydrogenase complexes."),
    "P00350": ("6-phosphogluconate dehydrogenase, decarboxylating", "gnd", "Oxidative pentose phosphate pathway enzyme producing NADPH."),
    "P00918": ("Carbonic anhydrase 2", "CA2", "Zinc enzyme catalysing reversible CO2 hydration; among the fastest enzymes known."),
    "P00760": ("Serine protease 1", "PRSS1", "Cationic trypsin: serine protease of digestion."),
    "P07550": ("Beta-2 adrenergic receptor", "ADRB2", "Prototypical class A GPCR for adrenaline; Gs-coupled."),
}

# ----------------------------------------------------------------------------- name casing
_CANON = {}
for _w in ("ATP ADP AMP GTP GDP GMP CTP UTP TTP NAD NADH NADP NADPH FAD FMN DNA RNA ABC HTH TPR PPR GPCR "
           "CRISPR HEPN DUF UPF SH2 SH3 PDZ WD40 TIM SDR MFS LRR PAS GAF CBS EAL GGDEF HD KH RRM PH SAM ACP AAA "
           "ECF PIN MCP TIR XRE KRAB BTB PAZ ANK HECT ENTH FERM UBA UBX SPRY ZZ CHAP "
           "NTF2 TPM HNH HAD SGNH GNAT PLP DHHC MBL PQQ YVTN NHL RCC1 VWA FHA FHA2 PKD PBP DMT EamA "
           "CHASE HAMP PTS PEP SRP HIT TLR LysM SCP EF Tu DEAD DEAH SNF2 RAMP "
           "MBT UBC GST CYP OB ARID BRCT FYVE PX PHD JmjC LIM POU HMG KOW CXXC DM SNARE SEC RND TRAM NUDIX MHC "
           "IgG HLA TNF IL TGF EGF FGF ATPase NTPase GTPase CoA PRC RuvC RuvB RecA RecB RecJ TonB ExbB ExbD "
           "MarR ArsR HxlR CopG VapC RelB RelE DinJ YafQ HigB HigA MazF MazE ParE ParD FabG GntR LysR TetR "
           "AraC LacI LuxR IclR DeoR LytTR OmpR NtrC PadR MerR AsnC Lrp CsoR PucR BlaI Fur Crp FNR "
           "Cas Cas1 Cas2 Cas3 Cas4 Cas5 Cas6 Cas7 Cas8 Cas9 Cas10 Cas12 Cas12a Cas12b Cas13 Cas13a Cas13b "
           "Cas13d Cas14 Csn1 Csn2 Csm6 Csx1 Cmr Cpf1 C2c2 IscB TnpB TnpA OmpA OmpF Sec61 SecA SecY "
           "tRNA mRNA rRNA tmRNA snRNA snoRNA miRNA siRNA dsRNA ssDNA dsDNA cDNA gp5 Vgr Na Mg Mn Zn Fe Cu Ni "
           "AlpA AtpZ AtpI RNase DNase RNAP II III IV VI VII VIII IX XI XII".split()):
    _CANON[_w.upper()] = _w
_CANON.update({"FEFE": "FeFe", "NIFE": "NiFe", "XLCGF7.1": "xlCGF7.1", "FABG": "FabG", "S8": "S8", "C1": "C1", "D": "D"})
_STOP = {"OF", "AND", "THE", "IN", "TO", "FOR", "WITH", "BY", "ON", "OR", "AN", "AT", "AS", "FROM", "INTO", "ITS",
         "NOT", "NON", "LIKE", "TYPE", "DOMAIN", "FAMILY", "PROTEIN", "SUBUNIT", "CHAIN", "FACTOR", "ALPHA", "BETA",
         "GAMMA", "DELTA", "OMEGA", "KAPPA", "SIGMA", "ZETA", "EPSILON", "THETA", "LAMBDA", "NOVEL", "PUTATIVE",
         "PROBABLE", "SMALL", "LARGE", "HEAVY", "LIGHT"}
_KEEP_UPPER_PREFIX = ("DUF", "UPF", "ABC", "TIM", "SDR", "WD", "GPCR", "HEPN", "CYP", "PPR", "TPR", "ATP", "NAD",
                      "HTH", "CRISPR", "PDZ", "SH", "LRR", "HLA", "CD", "IL", "TNF", "TGF", "EGF", "FGF", "MHC",
                      "NUDIX", "DEAD", "DEAH", "RCC", "NTF", "BRCT", "SNF", "KRAB", "PF", "COG", "TIGR", "PRK",
                      "CHAP", "GH", "CBM", "GT", "PL", "CE", "AA", "SLC", "FLJ", "KIAA", "DKFZ", "ORF")
_GENE_HEADS = {"PROTEIN", "GTPASE", "ATPASE", "SUBUNIT", "REGULATOR", "REPRESSOR", "ACTIVATOR", "CHAPERONE",
               "TRANSPORTER", "HELICASE", "LIPOPROTEIN", "PERMEASE", "PROTEASE", "NUCLEASE", "ENDONUCLEASE",
               "EXONUCLEASE", "KINASE", "PHOSPHATASE", "METHYLTRANSFERASE", "ACETYLTRANSFERASE", "ISOMERASE",
               "SYNTHASE", "REDUCTASE", "DEHYDROGENASE", "OXIDASE", "LIGASE", "HYDROLASE", "TRANSFERASE",
               "ANTIPORTER", "SYMPORTER", "CHANNEL", "RECEPTOR", "MATURATION", "ASSEMBLY", "PILIN", "FLAGELLIN"}
_NOT_GENE = {"LIKE", "TYPE", "FOLD", "ZINC", "IRON", "HEME", "COAT", "CORE", "TAIL", "HEAD", "BASE", "CELL",
             "WALL", "SEED", "LEAF", "ROOT", "LONG", "SHORT", "PORE", "SITE", "LOOP", "HAND", "BOX", "RICH",
             "POOR", "GATE", "HOOK", "FREE", "SPORE", "TOXIN", "UNIT", "PART", "FORM", "MOTIF", "REPEAT", "BETA",
             "IOTA", "ZETA", "ETA", "FAMILY", "CHAIN", "LIPID", "SUGAR", "AMINO", "ACID", "BLUE", "GREEN", "DARK",
             "HEAT", "COLD", "SALT", "ACYL", "ARYL", "ENOL", "KETO", "THIO", "OXO", "HALF", "MEMBER"}
_ROMAN = re.compile(r"^(?=[IVX]+$)X{0,3}(IX|IV|V?I{0,3})$")
_VOWEL = re.compile(r"[AEIOUY]")
_SEP = re.compile(r"([\s/\-(),\[\]:;+{}]+)")
_ALPHA_DIGITS = re.compile(r"^([A-Z]+)(\d+)([A-Z]*)$")


def _case_token(tok: str, first: bool) -> tuple[str, bool]:
    """Return (cased token, is_plain_lowercase)."""
    if tok in _CANON:
        return _CANON[tok], False
    if not any(c.isalpha() for c in tok):
        return tok, False
    if tok in _STOP:
        return tok.lower(), True
    if len(tok) == 1 or _ROMAN.match(tok):
        return tok, False
    m = _ALPHA_DIGITS.match(tok)
    if m:
        pre, dig, suf = m.groups()
        if len(pre) <= 2 or pre.startswith(_KEEP_UPPER_PREFIX) or len(suf) > 1:
            return tok, False
        return pre[0] + pre[1:].lower() + dig + suf.lower(), False   # CAS13A -> Cas13a, CSN1 -> Csn1
    if any(c.isdigit() for c in tok) or "_" in tok or "." in tok:
        return tok, False                                               # locus tags / ids stay verbatim
    if tok.isalpha() and len(tok) == 2:
        return tok, False                                               # two-letter tokens are acronyms
    if tok.isalpha() and len(tok) <= 5 and not _VOWEL.search(tok):
        return tok, False                                               # HTH, TPR, PPR, SDR, GTP ...
    return tok.lower(), True


def nice_title(raw: str | None) -> str:
    """Sentence-case an ALL-CAPS PDB COMPND/TITLE molecule name, keeping acronyms and gene symbols.

    'CRISPR-ASSOCIATED ENDONUCLEASE CAS9/CSN1' -> 'CRISPR-associated endonuclease Cas9/Csn1'.
    Mixed-case input (e.g. from UniProt) is returned unchanged apart from whitespace cleanup."""
    if not raw:
        return ""
    s = re.sub(r"\s+", " ", str(raw)).strip().strip(";").strip()
    s = re.sub(r"(\w)- (?=\w)", r"\1-", s)        # undo PDB line-wrap "DOMAIN- CONTAINING"
    if not s or any(c.islower() for c in s):
        return s
    parts = _SEP.split(s)
    out: list[str] = []
    first_word: bool | None = None
    words = [k for k, p in enumerate(parts) if p and not _SEP.fullmatch(p)]
    for k, p in enumerate(parts):
        if not p or _SEP.fullmatch(p):
            out.append(p)
            continue
        cased, plain = _case_token(p, first_word is None)
        if (p not in _CANON and len(words) >= 2 and k == words[-1] and len(p) == 4 and p.isalpha()
                and parts[words[-2]] in _GENE_HEADS and p not in _NOT_GENE and parts[k - 1] == " "):
            cased = p[0] + p[1:3].lower() + p[3]                        # 'GTPASE RSGA' -> 'GTPase RsgA'
        if first_word is None:
            first_word = plain
        out.append(cased)
    res = "".join(out)
    if first_word and res:
        res = res[0].upper() + res[1:]
    return res


def nice_organism(raw: str | None) -> str:
    """'STREPTOCOCCUS PYOGENES SEROTYPE M1' -> 'Streptococcus pyogenes serotype M1'."""
    if not raw:
        return ""
    s = re.sub(r"\s+", " ", str(raw)).strip().strip(";").strip()
    if not s or any(c.islower() for c in s):
        return s
    words = s.split(" ")
    out = []
    cap_next = True
    for w in words:
        if any(c.isdigit() for c in w) or "_" in w or (len(w) <= 3 and w.isalpha() and not _VOWEL.search(w)):
            out.append(w)
        elif cap_next:
            out.append(w[:1] + w[1:].lower())
        else:
            out.append(w.lower())
        cap_next = w in ("CANDIDATUS", "[CANDIDA]") or w.endswith(("CANDIDATUS",))
    return " ".join(out)


def clean_pdb_title(raw: str | None, acc: str | None = None) -> str:
    """Strip AlphaFold boilerplate and trailing '(ACC)' from a PDB TITLE string, then sentence-case."""
    if not raw:
        return ""
    s = re.sub(r"\s+", " ", str(raw)).strip()
    s = re.sub(r"^ALPHAFOLD (?:MONOMER |MULTIMER )?V[\d.]+ PREDICTION FOR\s*", "", s, flags=re.I)
    if acc:
        s = re.sub(r"\s*\(" + re.escape(acc) + r"\)\s*$", "", s, flags=re.I)
    s = re.sub(r"\s*\((?:UNIPROT|[A-Z0-9]{6,10})\)\s*$", "", s)
    return nice_title(s)


def parse_pdb_header(buf: bytes, acc: str | None = None) -> tuple[str, str]:
    """Parse COMPND MOLECULE (fallback TITLE) and SOURCE ORGANISM_SCIENTIFIC from a PDB header prefix."""
    title: list[str] = []
    comp: list[str] = []
    src: list[str] = []
    for ln in buf.decode("latin-1", "replace").splitlines():
        rec = ln[:6]
        if rec in ("ATOM  ", "HETATM", "MODEL "):
            break
        body = ln[10:].strip()
        if not body:
            continue
        tgt = title if rec == "TITLE " else comp if rec == "COMPND" else src if rec == "SOURCE" else None
        if tgt is None:
            continue
        if tgt and tgt[-1].endswith("-"):
            tgt[-1] += body
        else:
            tgt.append(body)
    compnd = " ".join(comp)
    m = re.search(r"MOLECULE:\s*(.*?)(?:;|$)", compnd)
    mol = m.group(1).strip() if m else ""
    t = mol or " ".join(title)
    m = re.search(r"ORGANISM_SCIENTIFIC:\s*(.*?)(?:;|$)", " ".join(src))
    org = m.group(1).strip() if m else ""
    return clean_pdb_title(t, acc), nice_organism(org)


def _clean_function(text: str) -> str:
    s = re.sub(r"\s*\{ECO:[^}]*\}", "", text)
    s = re.sub(r"\s*\((?:PubMed|PMID):[^)]*\)", "", s)
    s = re.sub(r"\s*\(By similarity\)", "", s)
    s = re.sub(r"\s+", " ", s).strip()
    if len(s) <= FUNCTION_NOTE_MAX:
        sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(])", s)
        return " ".join(sents[:2]).strip() if len(sents) > 2 and len(" ".join(sents[:2])) >= 60 else s
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(])", s)
    out = ""
    for snt in sents[:2]:
        cand = (out + " " + snt).strip()
        if len(cand) > FUNCTION_NOTE_MAX:
            break
        out = cand
    if not out:
        cut = s[:FUNCTION_NOTE_MAX - 1]
        cut = cut[:cut.rfind(" ")] if " " in cut else cut
        out = cut.rstrip(",;: ") + "\u2026"
    return out


def read_taxdump_names(need: set[int]) -> list[tuple[int, str | None, str | None]]:
    """One pass over NCBI names.dmp -> [(taxid, scientific name, common name)] for `need` (merged.dmp aware)."""
    names_dmp = TAXDUMP_DIR / "names.dmp"
    if not names_dmp.exists():
        return []
    merged: dict[int, int] = {}
    try:
        with open(TAXDUMP_DIR / "merged.dmp", "rb") as f:
            for ln in f:
                p = ln.split(b"\t|\t")
                merged[int(p[0])] = int(p[1].split(b"\t")[0])
    except OSError:
        pass
    want = set(need) | {merged[t] for t in need if t in merged}
    sci: dict[int, str] = {}
    com: dict[int, str] = {}
    with open(names_dmp, "rb") as f:
        for ln in f:
            tab = ln.find(b"\t")
            t = int(ln[:tab])
            if t not in want:
                continue
            p = ln.rstrip(b"\t|\n").split(b"\t|\t")
            cls = p[3]
            if cls == b"scientific name":
                sci[t] = p[1].decode("utf-8", "replace")
            elif cls == b"genbank common name" or (cls == b"common name" and t not in com):
                com[t] = p[1].decode("utf-8", "replace")
    rows = []
    for t in need:
        src = t if t in sci else merged.get(t, t)
        rows.append((t, sci.get(src), com.get(src)))
    return rows


def _primary_name(name: str) -> str:
    """'CRISPR-associated endonuclease Cas9/Csn1 (EC 3.1.-.-) (SpCas9)' -> 'CRISPR-associated endonuclease Cas9/Csn1'."""
    s = name.strip()
    while s.endswith(")"):
        depth = 0
        for k in range(len(s) - 1, -1, -1):
            depth += {")": 1, "(": -1}.get(s[k], 0)
            if depth == 0:
                break
        if k <= 0 or s[k - 1] != " ":
            break
        s = s[:k].rstrip()
    return s or name.strip()


def _fts_query(q: str) -> str | None:
    """Turn free text into a safe FTS5 MATCH expression (every token quoted; last token prefix-matched)."""
    toks = [t for t in re.findall(r"\w+", q.lower()) if t]
    if not toks:
        return None
    toks = toks[:12]
    parts = [f'"{t}"' for t in toks[:-1]]
    last = toks[-1]
    parts.append(f'"{last}"*' if len(last) >= 2 else f'"{last}"')
    return " ".join(parts)


def _rank_sql(col: str) -> str:
    whens = " ".join(f"WHEN '{k}' THEN {v}" for k, v in SOURCE_RANK.items())
    return f"(CASE {col} {whens} ELSE 1 END)"


_UPSERT_SQL = f"""
INSERT INTO proteins(dom_id, uniprot, title, gene, organism, function_note, source)
VALUES(?, ?, ?, ?, ?, ?, ?)
ON CONFLICT(dom_id) DO UPDATE SET
  uniprot = COALESCE(NULLIF(excluded.uniprot, ''), proteins.uniprot),
  title = CASE WHEN NULLIF(excluded.title, '') IS NULL THEN proteins.title
               WHEN NULLIF(proteins.title, '') IS NULL OR {_rank_sql('excluded.source')} >= {_rank_sql('proteins.source')}
               THEN excluded.title ELSE proteins.title END,
  gene = CASE WHEN NULLIF(excluded.gene, '') IS NULL THEN proteins.gene
              WHEN NULLIF(proteins.gene, '') IS NULL OR {_rank_sql('excluded.source')} >= {_rank_sql('proteins.source')}
              THEN excluded.gene ELSE proteins.gene END,
  organism = CASE WHEN NULLIF(excluded.organism, '') IS NULL THEN proteins.organism
                  WHEN NULLIF(proteins.organism, '') IS NULL OR {_rank_sql('excluded.source')} >= {_rank_sql('proteins.source')}
                  THEN excluded.organism ELSE proteins.organism END,
  function_note = CASE WHEN NULLIF(excluded.function_note, '') IS NULL THEN proteins.function_note
                       WHEN NULLIF(proteins.function_note, '') IS NULL OR proteins.function_note = 'none'
                            OR {_rank_sql('excluded.source')} >= {_rank_sql('proteins.source')}
                       THEN excluded.function_note ELSE proteins.function_note END,
  source = CASE WHEN {_rank_sql('excluded.source')} >= {_rank_sql('proteins.source')}
                THEN excluded.source ELSE proteins.source END
"""

_SCHEMA = """
CREATE TABLE IF NOT EXISTS proteins(dom_id INTEGER PRIMARY KEY, uniprot TEXT, title TEXT, gene TEXT,
                                    organism TEXT, function_note TEXT, source TEXT);
CREATE VIRTUAL TABLE IF NOT EXISTS proteins_fts USING fts5(uniprot, title, gene, organism,
    content='proteins', content_rowid='dom_id', tokenize='unicode61');
CREATE TRIGGER IF NOT EXISTS proteins_ai AFTER INSERT ON proteins BEGIN
  INSERT INTO proteins_fts(rowid, uniprot, title, gene, organism)
  VALUES (new.dom_id, new.uniprot, new.title, new.gene, new.organism);
END;
CREATE TRIGGER IF NOT EXISTS proteins_ad AFTER DELETE ON proteins BEGIN
  INSERT INTO proteins_fts(proteins_fts, rowid, uniprot, title, gene, organism)
  VALUES ('delete', old.dom_id, old.uniprot, old.title, old.gene, old.organism);
END;
CREATE TRIGGER IF NOT EXISTS proteins_au AFTER UPDATE ON proteins BEGIN
  INSERT INTO proteins_fts(proteins_fts, rowid, uniprot, title, gene, organism)
  VALUES ('delete', old.dom_id, old.uniprot, old.title, old.gene, old.organism);
  INSERT INTO proteins_fts(rowid, uniprot, title, gene, organism)
  VALUES (new.dom_id, new.uniprot, new.title, new.gene, new.organism);
END;
CREATE TABLE IF NOT EXISTS taxa(taxid INTEGER PRIMARY KEY, name TEXT, common TEXT);
CREATE TABLE IF NOT EXISTS kv(key TEXT PRIMARY KEY, value TEXT);
"""


@lru_cache(maxsize=1)
def crispr_catalog() -> tuple[dict, dict]:
    """Read Atlas CRISPR annotations and a ranked set of Cas13/HEPN benchmark accessions."""
    try:
        seeds = {row["acc"]: row for row in json.loads(CRISPR_SEEDS.read_text())["seeds"]}
    except (OSError, ValueError, KeyError):
        seeds = {}
    for acc in CAS13_REFERENCES:
        seeds.setdefault(acc, {"acc": acc, "cas_tag": "Cas13",
                               "protein_name": "CRISPR-associated endoribonuclease Cas13a", "gene_names": ""})

    queries, targets = {}, {}
    try:
        with CAS13_PAIRS.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                query, target = row["query"], row["target"]
                if query not in queries:
                    queries[query] = nice_title(row["query_desc"])
                if target not in targets and row["cos_ge_064"] == "True" and int(row["motif_coaligned"]) > 0:
                    targets[target] = nice_title(row["target_desc"])
    except (OSError, ValueError, KeyError):
        pass
    benchmark = {acc: queries.get(acc) or targets.get(acc) for acc in CAS13_BENCHMARK_REFERENCES}
    benchmark.update((acc, title) for acc, title in queries.items() if acc not in benchmark)
    benchmark.update((acc, title) for acc, title in targets.items() if acc not in benchmark)
    return seeds, benchmark


def _out(v) -> str:
    return "" if v is None or v == "none" else str(v)


class MetaIndex:
    def __init__(self, atlas_dir: Path, pdb_dir: Path, base) -> None:
        t0 = time.time()
        self.atlas_dir = Path(atlas_dir)
        self.pdb_dir = Path(pdb_dir)
        self.base = base
        self._lock = threading.RLock()
        self._read_local = threading.local()
        self._read_connections: list[sqlite3.Connection] = []
        self._read_lock = threading.Lock()
        self._closed = False
        self._remote_sem = threading.Semaphore(4)
        self._remote_lock = threading.Lock()
        self._remote_inflight: dict[str, tuple[threading.Event, list[dict]]] = {}
        self._remote_cache: dict[str, tuple[float, list[tuple[str, str, str, str]]]] = {}
        self._pdb_lock = threading.Lock()
        self._pool: ThreadPoolExecutor | None = None
        self._pending: set[int] = set()
        self._tax_build_lock = threading.Lock()
        self._tax_order: np.ndarray | None = None
        self._tax_sorted: np.ndarray | None = None
        self.load_info: dict = {}
        seeds, benchmark = crispr_catalog()
        self._crispr_seeds = {i: row for acc, row in seeds.items() if (i := self._lookup(acc)) is not None}
        self._cas13_benchmark = {i: title for acc, title in benchmark.items() if (i := self._lookup(acc)) is not None}

        # ---- RAM taxonomy
        self.N = int(getattr(base, "N", 0) or 0)
        try:
            z = np.load(TAXONOMY_NPZ)
            self.superkingdom = np.asarray(z["superkingdom"], dtype=np.uint8)
            self.taxid = np.asarray(z["taxid"], dtype=np.uint32)
            self.is_human = np.asarray(z["is_human"], dtype=bool)
            self.cluster_size = np.asarray(z["cluster_size"], dtype=np.uint32)
            if self.N and len(self.taxid) != self.N:
                raise ValueError(f"taxonomy has {len(self.taxid)} rows != base.N {self.N}")
            self.N = self.N or len(self.taxid)
            self.has_taxonomy = True
        except Exception as e:  # noqa: BLE001 - graceful fallback
            n = self.N
            self.superkingdom = np.zeros(n, np.uint8)
            self.taxid = np.zeros(n, np.uint32)
            self.is_human = np.zeros(n, bool)
            self.cluster_size = np.zeros(n, np.uint32)
            self.has_taxonomy = False
            self.load_info["taxonomy_error"] = repr(e)
        deg_path = self.atlas_dir / "deg_snorm8.u32"
        try:
            deg = np.fromfile(deg_path, dtype=np.uint32)
            self.degree = deg if len(deg) == self.N else np.zeros(self.N, np.uint32)
        except OSError:
            self.degree = np.zeros(self.N, np.uint32)

        # ---- SQLite
        src_db = self.atlas_dir / "protein_meta.sqlite"
        override_db = os.environ.get("AFDB_META_SQLITE")
        if override_db:
            self.db_path = Path(override_db)
            self.db_path.parent.mkdir(parents=True, exist_ok=True)
            if not self.db_path.exists() and src_db.exists():
                tmp_db = self.db_path.with_suffix(".sqlite.tmp")
                shutil.copy2(src_db, tmp_db)
                os.replace(tmp_db, self.db_path)
        else:
            self.db_path = src_db
        self._read_uri = f"file:{urllib.parse.quote(str(self.db_path.absolute()), safe='/')}?mode=ro"
        self.con = sqlite3.connect(str(self.db_path), check_same_thread=False, timeout=5.0)
        with self._lock:
            self.con.execute("PRAGMA journal_mode=WAL")
            self.con.execute("PRAGMA busy_timeout=5000")
            self.con.execute("PRAGMA synchronous=NORMAL")
            self.con.executescript(_SCHEMA)
            self.con.commit()

        # ---- taxid -> scientific name (cached in SQLite after one names.dmp pass)
        self.taxid_names: dict[int, str] = {}
        self.taxid_common: dict[int, str] = {}
        self._load_taxa()
        self._taxa_lower = sorted(((n.lower(), t) for t, n in self.taxid_names.items()))
        self._common_lower = sorted(((n.lower(), t) for t, n in self.taxid_common.items()))

        # ---- seed on first creation
        with self._read_con() as con:
            n_rows = con.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
        if n_rows < 1000:
            self.load_info["seeded"] = self._seed()
        self.load_info["community_synced"] = self._sync_community_annotations()
        with self._read_con() as con:
            self.load_info["n_cached"] = con.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
        self.load_s = time.time() - t0
        self.load_info["load_s"] = round(self.load_s, 3)

    # ------------------------------------------------------------------ taxonomy
    def _load_taxa(self) -> None:
        with self._read_con() as con:
            rows = con.execute("SELECT taxid, name, common FROM taxa").fetchall()
        need = set(int(t) for t in np.unique(self.taxid)) if self.has_taxonomy else set()
        need.discard(0)
        have = {int(r[0]) for r in rows}
        if need and not need <= have:
            self._build_taxa(need - have)
            with self._read_con() as con:
                rows = con.execute("SELECT taxid, name, common FROM taxa").fetchall()
        for t, n, c in rows:
            if n:
                self.taxid_names[int(t)] = n
            if c:
                self.taxid_common[int(t)] = c

    def _build_taxa(self, need: set[int]) -> None:
        rows = read_taxdump_names(need)
        if not rows:
            return
        with self._lock:
            self.con.executemany("INSERT OR REPLACE INTO taxa(taxid, name, common) VALUES(?,?,?)", rows)
            self.con.commit()

    def taxonomy_brief(self, dom_id: int) -> dict:
        i = int(dom_id)
        if not (0 <= i < len(self.taxid)):
            return {"organism": None, "superkingdom": 0, "superkingdom_name": "Unknown", "is_human": False,
                    "cluster_size": 0}
        sk = int(self.superkingdom[i])
        return {
            "organism": self.taxid_names.get(int(self.taxid[i])),
            "superkingdom": sk,
            "superkingdom_name": SUPERKINGDOM_NAMES.get(sk, "Unknown"),
            "is_human": bool(self.is_human[i]),
            "cluster_size": int(self.cluster_size[i]),
        }

    # ------------------------------------------------------------------ SQLite helpers
    @contextmanager
    def _read_con(self) -> Iterator[sqlite3.Connection]:
        if self._closed:
            raise sqlite3.ProgrammingError("MetaIndex is closed")
        con = getattr(self._read_local, "con", None)
        if con is None:
            try:
                # Each thread uses its own connection. Shutdown can close it from another thread.
                con = sqlite3.connect(self._read_uri, uri=True, timeout=5.0, check_same_thread=False)
                con.execute("PRAGMA busy_timeout=5000")
                con.execute("PRAGMA query_only=ON")
            except sqlite3.OperationalError:
                if con is not None:
                    con.close()
                with self._lock:
                    yield self.con
                return
            with self._read_lock:
                if self._closed:
                    con.close()
                    raise sqlite3.ProgrammingError("MetaIndex is closed")
                self._read_connections.append(con)
                self._read_local.con = con
        yield con

    def _acc(self, i: int) -> str | None:
        try:
            return self.base.name(int(i)) if self.base is not None else None
        except Exception:  # noqa: BLE001
            return None

    def _lookup(self, acc: str) -> int | None:
        if self.base is None or not acc:
            return None
        try:
            r = self.base.lookup(acc)
        except Exception:  # noqa: BLE001
            return None
        return None if r is None else int(r)

    def _upsert(self, rows: list[tuple]) -> None:
        """rows: (dom_id, uniprot, title, gene, organism, function_note, source)."""
        if not rows:
            return
        with self._lock:
            self.con.executemany(_UPSERT_SQL, rows)
            self.con.commit()

    def _fetch_rows(self, ids: list[int]) -> dict[int, tuple]:
        out: dict[int, tuple] = {}
        ids = [int(i) for i in ids]
        if not ids:
            return out
        with self._read_con() as con:
            for k in range(0, len(ids), 900):
                chunk = ids[k:k + 900]
                q = ("SELECT dom_id, uniprot, title, gene, organism, function_note, source FROM proteins "
                     f"WHERE dom_id IN ({','.join('?' * len(chunk))})")
                for r in con.execute(q, chunk):
                    out[int(r[0])] = r
        return out

    def _organism_for(self, i: int, pdb_org: str | None = None) -> str:
        if 0 <= i < len(self.taxid):
            n = self.taxid_names.get(int(self.taxid[i]))
            if n:
                return n
        return pdb_org or ""

    # ------------------------------------------------------------------ seeding
    def _sync_community_annotations(self) -> int:
        """Upsert DOI-cited community annotations whenever data/community_annotations.tsv changes."""
        path = COMMUNITY_ANNOTATIONS
        if not path.is_file():
            return 0
        try:
            raw = path.read_bytes()
        except OSError:
            return 0
        sha = hashlib.sha256(raw).hexdigest()[:16]
        with self._read_con() as con:
            row = con.execute("SELECT value FROM kv WHERE key='community_sha'").fetchone()
        if row and row[0] == sha:
            return 0
        rows = []
        lines = [ln for ln in raw.decode("utf-8", errors="replace").splitlines()
                 if ln.strip() and not ln.lstrip().startswith("#")]
        if len(lines) >= 2:
            for rec in csv.DictReader(lines, delimiter="\t"):
                acc = (rec.get("uniprot") or "").strip().upper()
                title = (rec.get("name") or "").strip()
                if not acc or not title:
                    continue
                i = self._lookup(acc)
                if i is None:
                    continue
                gene = (rec.get("gene") or "").strip() or None
                note = (rec.get("note") or "").strip()
                cite = (rec.get("citation") or "").strip()
                doi = (rec.get("doi") or "").strip()
                if not note and (cite or doi):
                    note = f"{cite} (doi:{doi})" if cite and doi else (cite or f"doi:{doi}")
                rows.append((i, acc, title, gene, self._organism_for(i), note or None, "community"))
        if rows:
            self._upsert(rows)
        with self._lock:
            self.con.execute("INSERT OR REPLACE INTO kv(key, value) VALUES('community_sha', ?)", (sha,))
            self.con.commit()
        return len(rows)

    def _seed(self) -> dict:
        counts = {"profile": 0, "annotation": 0, "curated": 0}
        if self.base is None:
            return {"skipped": "no base (accessions cannot be verified)"}
        rows: list[tuple] = []
        try:
            prof = json.loads(PROFILE_CACHE.read_text())
            for c in prof.get("continents", []):
                for p in c.get("proteins", []):
                    acc = p.get("uniprot")
                    i = self._lookup(acc)
                    if i is None or (p.get("i") is not None and int(p["i"]) != i):
                        continue
                    title = nice_title(p.get("molecule") or clean_pdb_title(p.get("title"), acc))
                    rows.append((i, acc, title, None, self._organism_for(i, nice_organism(p.get("organism"))),
                                 None, "profile"))
                    counts["profile"] += 1
        except (OSError, ValueError) as e:
            counts["profile_error"] = repr(e)
        try:
            ann = json.loads((self.atlas_dir / "continent_annotations.json").read_text())
            for c in ann.get("continents", []):
                for lm in c.get("landmarks", []):
                    acc = lm.get("uniprot")
                    i = self._lookup(acc)
                    if i is None:
                        continue
                    title = lm.get("title") or nice_title(lm.get("title_raw"))
                    rows.append((i, acc, title, None, self._organism_for(i, lm.get("organism")), None, "annotation"))
                    counts["annotation"] += 1
        except (OSError, ValueError) as e:
            counts["annotation_error"] = repr(e)
        for acc, (title, gene, note) in CURATED.items():
            i = self._lookup(acc)
            if i is None:
                continue
            rows.append((i, acc, title, gene, self._organism_for(i), note, "curated"))
            counts["curated"] += 1
        self._upsert(rows)
        with self._lock:
            self.con.execute("INSERT OR REPLACE INTO kv(key, value) VALUES('schema_version', ?)", (SCHEMA_VERSION,))
            self.con.execute("INSERT OR REPLACE INTO kv(key, value) VALUES('seeded_at', ?)", (time.strftime("%F %T"),))
            self.con.commit()
        return counts

    # ------------------------------------------------------------------ descriptions
    def get_cached_meta(self, dom_ids: list[int]) -> dict[int, dict]:
        rows = self._fetch_rows([i for i in dom_ids if 0 <= int(i) < max(self.N, 1)])
        return {i: {"title": _out(r[2]), "gene": _out(r[3]), "organism": _out(r[4]), "function_note": _out(r[5])}
                for i, r in rows.items()}

    def _read_pdb(self, i: int, acc: str) -> tuple:
        try:
            with open(self.pdb_dir / f"{acc}.pdb", "rb") as f:
                buf = f.read(PDB_HEADER_BYTES)
        except OSError:
            return (i, acc, None, None)
        title, org = parse_pdb_header(buf, acc)
        return (i, acc, title, org)

    def _pdb_row(self, res: tuple) -> tuple | None:
        i, acc, title, org = res
        if title is None:
            return None
        return (i, acc, title or "Uncharacterized protein", None, self._organism_for(i, org), None, "pdb")

    def _on_late_pdb(self, fut) -> None:
        try:
            res = fut.result()
            row = self._pdb_row(res)
            if row:
                self._upsert([row])
        except Exception:  # noqa: BLE001
            pass
        finally:
            with self._pdb_lock:
                self._pending.discard(getattr(fut, "_meta_dom_id", -1))

    def get_descriptions(self, dom_ids: list[int], max_pdb_reads: int = 36, timeout_s: float = 0.6) -> dict[int, dict]:
        ids: list[int] = []
        seen = set()
        for x in dom_ids:
            i = int(x)
            if 0 <= i < self.N and i not in seen:
                seen.add(i)
                ids.append(i)
        rows = self._fetch_rows(ids)
        out: dict[int, dict] = {}
        for i in ids:
            tb = self.taxonomy_brief(i)
            r = rows.get(i)
            out[i] = {"title": _out(r[2]) if r else "", "gene": _out(r[3]) if r else "",
                      "organism": (_out(r[4]) if r else "") or (tb["organism"] or ""),
                      "superkingdom_name": tb["superkingdom_name"],
                      "function_note": _out(r[5]) if r else ""}
        missing = [i for i in ids if not out[i]["title"]]
        with self._pdb_lock:
            missing = [i for i in missing if i not in self._pending][:max(0, int(max_pdb_reads))]
            self._pending.update(missing)
            if missing and self._pool is None:
                self._pool = ThreadPoolExecutor(PDB_IO_THREADS, thread_name_prefix="meta-pdb")
        if not missing:
            return out
        futs = []
        for i in missing:
            acc = self._acc(i)
            if not acc:
                with self._pdb_lock:
                    self._pending.discard(i)
                continue
            f = self._pool.submit(self._read_pdb, i, acc)
            f._meta_dom_id = i  # type: ignore[attr-defined]
            futs.append(f)
        done, not_done = wait(futs, timeout=max(0.0, timeout_s))
        new_rows = []
        for f in done:
            try:
                row = self._pdb_row(f.result())
            except Exception:  # noqa: BLE001
                row = None
            with self._pdb_lock:
                self._pending.discard(f._meta_dom_id)  # type: ignore[attr-defined]
            if row:
                new_rows.append(row)
                i = row[0]
                out[i]["title"] = row[2] or ""
                out[i]["organism"] = row[4] or out[i]["organism"]
        self._upsert(new_rows)
        for f in not_done:
            f.add_done_callback(self._on_late_pdb)
        return out

    # ------------------------------------------------------------------ UniProt
    def _http_get(self, url: str, timeout_s: float) -> bytes | None:
        """Return None when all UniProt request slots are busy."""
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "*/*"})
        if not self._remote_sem.acquire(timeout=REMOTE_WAIT_S):
            return None
        try:
            with urllib.request.urlopen(req, timeout=min(timeout_s, REMOTE_TIMEOUT_S)) as r:
                return r.read()
        finally:
            self._remote_sem.release()

    def _fetch_uniprot(self, acc: str, timeout_s: float) -> dict | None:
        with self._remote_lock:
            pending = self._remote_inflight.get(acc)
            if pending is None:
                pending = self._remote_inflight[acc] = (threading.Event(), [])
                leader = True
            else:
                leader = False
        done, result = pending
        if not leader:
            # Bound duplicate callers' wait so a popular accession cannot exhaust request threads.
            if done.wait(timeout=REMOTE_WAIT_S) and result:
                return result[0]
            return None

        url = (f"{UNIPROT_REST}/{acc}.json?"
               + urllib.parse.urlencode({"fields": "accession,protein_name,gene_primary,organism_name,cc_function"}))
        try:
            body = self._http_get(url, timeout_s)
            if body is not None:
                data = json.loads(body)
                if isinstance(data, dict):
                    result.append(data)
        except Exception:  # noqa: BLE001 - network failure: do not cache
            pass
        finally:
            with self._remote_lock:
                del self._remote_inflight[acc]
                done.set()
        return result[0] if result else None

    def fetch_uniprot_entry(self, dom_id: int, uniprot: str, timeout_s: float = 2.5) -> dict:
        i = int(dom_id)
        r = self._fetch_rows([i]).get(i)
        if r and (r[6] == "uniprot" or (r[5] not in (None, ""))):
            return {"title": _out(r[2]), "gene": _out(r[3]), "organism": _out(r[4]) or self._organism_for(i),
                    "function_note": _out(r[5]), "source": r[6] or "cache"}
        acc = (uniprot or self._acc(i) or "").strip().upper()
        m = _AF_ID_RE.match(acc)
        if m:
            acc = m.group(1)
        fallback = {"title": _out(r[2]) if r else "", "gene": _out(r[3]) if r else "",
                    "organism": (_out(r[4]) if r else "") or self._organism_for(i), "function_note": "",
                    "source": "unavailable"}
        if not _ACC_RE.match(acc):
            return fallback
        d = self._fetch_uniprot(acc, timeout_s)
        if d is None:
            return fallback
        pd = d.get("proteinDescription") or {}
        name = ((pd.get("recommendedName") or {}).get("fullName") or {}).get("value")
        if not name:
            for sub in pd.get("submissionNames") or []:
                name = (sub.get("fullName") or {}).get("value")
                if name:
                    break
        gene = ""
        for g in d.get("genes") or []:
            gene = (g.get("geneName") or {}).get("value") or ""
            if gene:
                break
        organism = (d.get("organism") or {}).get("scientificName") or ""
        texts = []
        for c in d.get("comments") or []:
            if c.get("commentType") == "FUNCTION":
                texts += [t.get("value", "") for t in c.get("texts") or [] if t.get("value")]
        note = _clean_function(" ".join(texts)) if texts else ""
        title = name or fallback["title"]
        org = organism or self._organism_for(i)
        self._upsert([(i, acc, title, gene or None, org, note or "none", "uniprot")])
        return {"title": title, "gene": gene, "organism": org, "function_note": note, "source": "uniprot"}

    def _remote_search(self, q: str, timeout_s: float = 3.0) -> tuple[list[tuple[str, str, str, str]], bool]:
        """Returns (hits, fresh); `fresh` is False when served from the 10-min TTL cache."""
        key = re.sub(r"\s+", " ", q.strip().lower())
        now = time.time()
        with self._remote_lock:
            hit = self._remote_cache.get(key)
        if hit and hit[0] > now:
            return hit[1], False
        safe = re.sub(r"\s+", " ", re.sub(r"[^\w\s\-.']", " ", q)).strip()
        if not safe:
            return [], False
        # Field-restricted: free text also matches citations/comments (e.g. 'cas9' -> unrelated Zelda TF).
        fields = [f'protein_name:"{safe}"', f'organism_name:"{safe}"']
        if " " not in safe:
            fields.insert(1, f"gene:{safe}")
        params = {"query": f"({' OR '.join(fields)}) AND (database:alphafolddb)",
                  "fields": "accession,protein_name,gene_primary,organism_name", "format": "tsv", "size": "500"}
        url = f"{UNIPROT_REST}/search?" + urllib.parse.urlencode(params)
        try:
            body = self._http_get(url, timeout_s)
        except Exception:  # noqa: BLE001
            with self._remote_lock:
                self._remote_cache[key] = (now + REMOTE_FAIL_TTL_S, [])
            return [], False
        if body is None:
            return [], False
        res = []
        for ln in body.decode("utf-8", "replace").splitlines()[1:]:
            p = ln.split("\t")
            if len(p) >= 4 and p[0]:
                res.append((p[0].strip(), _primary_name(p[1].strip()), p[2].strip(), p[3].strip()))
        with self._remote_lock:
            if len(self._remote_cache) > 512:
                self._remote_cache = {k: v for k, v in self._remote_cache.items() if v[0] > now}
            self._remote_cache[key] = (now + REMOTE_TTL_S, res)
        return res, True

    # ------------------------------------------------------------------ search
    def _organism_taxids(self, q: str) -> tuple[list[int], list[int]]:
        """(taxids whose scientific/common name equals q, taxids whose name starts with q + word boundary)."""
        ql = re.sub(r"\s+", " ", q.strip().lower())
        if len(ql) < 3 or not re.search(r"[a-z]{3}", ql):
            return [], []
        exact, pref = [], []
        for lst in (self._taxa_lower, self._common_lower):
            lo = _bisect_left(lst, ql)
            for k in range(lo, len(lst)):
                name, t = lst[k]
                if not name.startswith(ql):
                    break
                if name == ql:
                    exact.append(t)
                elif name[len(ql)] in " ([":   # word boundary: 'escherichia coli' -> 'escherichia coli k-12'
                    pref.append(t)
                if len(pref) > 5000:
                    break
        exact = list(dict.fromkeys(exact))
        return exact, [t for t in dict.fromkeys(pref) if t not in set(exact)]

    def _organism_members(self, taxids: list[int], limit: int) -> list[int]:
        if not taxids or not self.has_taxonomy:
            return []
        if self._tax_order is None:
            with self._tax_build_lock:
                if self._tax_order is None:
                    order = np.argsort(self.taxid, kind="stable").astype(np.int64)
                    sorted_taxids = self.taxid[order]
                    self._tax_sorted = sorted_taxids
                    self._tax_order = order
        order, srt = self._tax_order, self._tax_sorted
        keys = np.asarray(taxids, dtype=srt.dtype)       # same dtype: no 2M-element promotion per call
        los = np.searchsorted(srt, keys, "left")
        his = np.searchsorted(srt, keys, "right")
        parts = [order[lo:hi] for lo, hi in zip(los.tolist(), his.tolist()) if hi > lo]
        if not parts:
            return []
        ids = np.concatenate(parts)
        key = np.lexsort((-self.degree[ids].astype(np.int64), -self.cluster_size[ids].astype(np.int64)))
        return [int(x) for x in ids[key[:limit]]]

    def search(self, query: str, limit: int = 20, allow_remote: bool = True) -> list[dict]:
        q = (query or "").strip()
        limit = max(1, int(limit))
        if not q or self.N == 0:
            return []
        hits: list[tuple[int, str]] = []
        seen: set[int] = set()

        def add(i: int, src: str) -> None:
            if 0 <= i < self.N and i not in seen and len(hits) < limit:
                seen.add(i)
                hits.append((i, src))

        qu = q.upper()
        m = _AF_ID_RE.match(qu)
        acc_q = m.group(1) if m else qu
        # 1) numeric dom_id, exact accession
        if q.isdigit() and 0 <= int(q) < self.N:
            add(int(q), "dom_id")
        exact = self._lookup(acc_q) if re.fullmatch(r"[A-Z0-9_.\-]+", acc_q) else None
        if exact is not None:
            add(exact, "accession")
        ql = q.casefold()
        is_cas13 = re.fullmatch(r"cas13[a-z]*", ql) is not None or ql in _CAS13_ALIASES
        cas_tag = "Cas13" if is_cas13 else _CAS_ALIASES.get(ql)
        is_crispr = is_cas13 or cas_tag is not None or ql == "crispr"
        if cas_tag and not is_cas13:
            references = ("Q99ZW2", "J7RUA5") if cas_tag == "Cas9" else ("U2UMQ6", "A0Q7Q2")
            for acc in references:
                i = self._lookup(acc)
                if i is not None:
                    add(i, "crispr_curated")
        # 1b) exact species / common name ('Homo sapiens', 'human', 'E. coli' strain names): that organism's
        #     proteins first, titled ones before untitled, each by AFDB cluster size then structural degree.
        exact_tax, pref_tax = self._organism_taxids(q)
        if exact_tax:
            cand = self._organism_members(exact_tax, 400)
            titled = set(self._fetch_rows(cand))
            for i in sorted(cand, key=lambda x: x not in titled):
                add(i, "organism")
        # 2) FTS5 title/gene/organism — guard against huge common tokens ('pro', 'protein' -> 1.66M rows)
        #    by probing up to 25k rowids first: rank inside a subquery for normal queries, and skip full
        #    BM25 scoring on giant match sets so common-word keystrokes stay <150 ms instead of >2 s.
        fts = _fts_query(q)
        cand = []
        if fts:
            k_cand = max(100, limit * 5)
            try:
                with self._read_con() as con:
                    probe = con.execute(
                        "SELECT rowid FROM proteins_fts WHERE proteins_fts MATCH ? LIMIT 25001",
                        (fts,),
                    ).fetchall()
                    if len(probe) > 25000:
                        sample_ids = [r[0] for r in probe[:max(500, limit * 10)]]
                        placeholders = ",".join("?" * len(sample_ids))
                        cand = con.execute(
                            f"SELECT dom_id, gene, source, 0.0 AS r, title FROM proteins WHERE dom_id IN ({placeholders})",
                            sample_ids,
                        ).fetchall()
                    elif probe:
                        cand = con.execute(
                            "SELECT p.dom_id, p.gene, p.source, m.r, p.title "
                            "FROM ("
                            "  SELECT rowid, bm25(proteins_fts, 10.0, 5.0, 8.0, 1.0) AS r "
                            "  FROM proteins_fts WHERE proteins_fts MATCH ? ORDER BY r LIMIT ?"
                            ") m JOIN proteins p ON p.dom_id = m.rowid",
                            (fts, k_cand),
                        ).fetchall()
            except sqlite3.Error:
                cand = []
            cand.sort(key=lambda r: (0 if (r[1] or "").lower() == ql else 1,
                                     -SOURCE_RANK.get(r[2] or "", 1) if (r[2] in ("curated", "uniprot")) else 0,
                                     r[3]))
        if is_cas13:
            if ql not in _CAS13_ALIASES:
                title_term = r"cas13[a-z]?" if ql == "cas13" else ql
                term = re.compile(rf"\b{title_term}\b", re.I)
                for i, _, _, _, title in cand:
                    if i not in self._cas13_benchmark and term.search(title or ""):
                        add(i, "fts")
            for acc in CAS13_REFERENCES:
                i = self._lookup(acc)
                if i is not None:
                    add(i, "crispr_curated")
            for i in self._cas13_benchmark:
                add(i, "cas13_curated")
        for i, _, _, _, _ in cand:
            add(i, "fts")
        if is_crispr and not is_cas13:
            for i, row in self._crispr_seeds.items():
                if cas_tag is None or row["cas_tag"] == cas_tag:
                    add(i, "crispr_curated")
        # 3) remote UniProt (only when local results are thin and q looks like a biological term)
        pref_ids = self.base.prefix(qu, limit) if (self.base is not None and re.fullmatch(r"[A-Z0-9]+", qu)) else []
        pure_acc_prefix = bool(re.fullmatch(r"[A-Z0-9]+", qu)) and any(c.isdigit() for c in qu) and len(pref_ids) >= 6
        bio_term = bool(re.search(r"[^\W\d_]{2,}|[^\W_]{3,}", q))   # junk like 'a-b:c/d*()' never goes remote
        if (allow_remote and not is_crispr and len(hits) < limit and len(q) >= 2 and bio_term and not q.isdigit() and exact is None
                and not pure_acc_prefix):
            remote, fresh = self._remote_search(q)
            rows = []
            qtok = re.findall(r"\w+", q.lower())
            for acc, pname, gene, org in remote:
                # UniProt field search is fuzzy (gene:cas13 also hits 'cas1_3'): keep hits where every
                # query token prefixes a word of the name, gene or organism.
                words = re.findall(r"[^\W_]+", f"{pname} {gene} {org}".lower())
                if not all(any(w.startswith(t) for w in words) for t in qtok):
                    continue
                i = self._lookup(acc)
                if i is None:
                    continue
                rows.append((i, acc, pname or None, gene.split(" ")[0] if gene else None,
                             self._organism_for(i, org), None, "uniprot_search"))
                add(i, "uniprot_remote")
            if rows and fresh:
                self._upsert(rows)
        # 4) accession prefix
        for i in pref_ids:
            add(int(i), "prefix")
        # 5) organism / species
        if len(hits) < limit:
            for i in self._organism_members(exact_tax + pref_tax, limit):
                add(i, "organism")
        rows = self._fetch_rows([i for i, _ in hits])
        out = []
        for i, src in hits:
            r = rows.get(i)
            tb = self.taxonomy_brief(i)
            title = _out(r[2]) if r else ""
            gene = _out(r[3]) if r else ""
            if is_crispr:
                seed = self._crispr_seeds.get(i, {})
                title = title or seed.get("protein_name") or self._cas13_benchmark.get(i)
                if not gene:
                    gene = next(iter(seed.get("gene_names", "").split()), None)
                if src == "cas13_curated" and (not title or title.casefold().startswith(
                        ("uncharacterized protein", "uncharacterised protein", "hypothetical protein",
                         "unknown protein"))):
                    gene = _CAS13_NOTE
            out.append({"dom_id": i, "uniprot": (r[1] if r and r[1] else self._acc(i)),
                        "title": title or None, "gene": gene or None,
                        "organism": ((_out(r[4]) if r else "") or tb["organism"]) or None,
                        "superkingdom": tb["superkingdom"], "superkingdom_name": tb["superkingdom_name"],
                        "match_source": src})
        return out

    # ------------------------------------------------------------------ bulk ingest
    def ingest_tsv(self, tsv_path: Path, batch_size: int = 20000) -> int:
        """Import `dom_id\\tuniprot\\ttitle\\torganism` (scan_pdb_titles output). Returns rows ingested."""
        n = 0
        batch: list[tuple] = []

        def flush() -> None:
            nonlocal batch
            self._upsert(batch)
            batch = []

        with open(tsv_path, "r", encoding="utf-8", errors="replace") as f:
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                try:
                    i = int(p[0])
                except ValueError:
                    continue
                acc = p[1].strip()
                if not (0 <= i < self.N):
                    continue
                if self.base is not None and self._acc(i) not in (None, acc):
                    continue
                title = clean_pdb_title(p[2], acc) or "Uncharacterized protein"
                org = self._organism_for(i, nice_organism(p[3] if len(p) > 3 else ""))
                batch.append((i, acc, title, None, org, None, "scan"))
                n += 1
                if len(batch) >= batch_size:
                    flush()
        flush()
        return n

    def close(self) -> None:
        if self._pool is not None:
            self._pool.shutdown(wait=False, cancel_futures=True)
        with self._read_lock:
            self._closed = True
            read_connections, self._read_connections = self._read_connections, []
        for con in read_connections:
            con.close()
        with self._lock:
            self.con.close()


def _bisect_left(lst: list[tuple[str, int]], key: str) -> int:
    lo, hi = 0, len(lst)
    while lo < hi:
        mid = (lo + hi) // 2
        if lst[mid][0] < key:
            lo = mid + 1
        else:
            hi = mid
    return lo


# ============================================================================ continent enrichment
_GENERIC_ORG = re.compile(r"(\bbacterium\b|\barchaeon\b|uncultured|unclassified|metagenome|environmental|"
                          r"\bsp\.(\s|$)|\bcandidate division\b|\bincertae sedis\b)", re.I)


def continent_taxonomy_stats(labels: np.ndarray, superkingdom: np.ndarray, is_human: np.ndarray,
                             cluster_size: np.ndarray, taxid: np.ndarray, taxid_names: dict[int, str],
                             n_clusters: int = 16) -> dict[int, dict]:
    out: dict[int, dict] = {}
    for c in range(n_clusters):
        m = labels == c
        n = int(m.sum())
        if n == 0:
            continue
        sk = np.bincount(superkingdom[m], minlength=5)
        t, cnt = np.unique(taxid[m], return_counts=True)
        order = np.argsort(-cnt, kind="stable")
        named = [(taxid_names.get(int(t[k]), f"taxid {int(t[k])}"), int(cnt[k])) for k in order[:400]]
        specific = [x for x in named if not _GENERIC_ORG.search(x[0])]
        top = (specific if len(specific) >= 3 else named)[:3]
        out[c] = {
            "pct_bacteria": round(100.0 * sk[1] / n, 1),
            "pct_archaea": round(100.0 * sk[2] / n, 1),
            "pct_eukaryota": round(100.0 * sk[3] / n, 1),
            "pct_unknown_kingdom": round(100.0 * sk[0] / n, 1),
            "n_human": int(is_human[m].sum()),
            "median_cluster_size": round(float(np.median(cluster_size[m])), 1),
            "top_organisms": [name for name, _ in top],
            "top_organism_counts": [[name, c_] for name, c_ in top],
        }
        if sk[4]:
            out[c]["pct_viruses"] = round(100.0 * sk[4] / n, 1)
    return out


def enrich_continent_annotations(atlas_dir: Path = DEFAULT_ATLAS_DIR, extra_links: list[Path] | None = None) -> dict:
    """Add whole-continent taxonomy stats to continent_annotations.json.

    The file is written to a temp file and atomically renamed over EVERY hardlinked copy (same new inode),
    so readers never see a partial file and all copies stay identical hardlinks."""
    atlas_dir = Path(atlas_dir)
    path = atlas_dir / "continent_annotations.json"
    st0 = path.stat()
    links = [path] + [Path(p) for p in (extra_links or [])]
    for p in links[1:]:
        s = p.stat()
        if (s.st_ino, s.st_dev) != (st0.st_ino, st0.st_dev):
            raise RuntimeError(f"{p} is not a hardlink of {path}")
    labels = np.fromfile(atlas_dir / "spectral_cluster16.u8", dtype=np.uint8)
    z = np.load(TAXONOMY_NPZ)
    sk, hum, cs, tx = (np.asarray(z[k]) for k in ("superkingdom", "is_human", "cluster_size", "taxid"))
    if len(labels) != len(tx):
        raise RuntimeError(f"labels {len(labels)} != taxonomy {len(tx)}")
    mi_names = _taxid_names_from_sqlite(atlas_dir / "protein_meta.sqlite")
    need = {int(t) for t in np.unique(tx)} - set(mi_names)
    if need:
        mi_names.update({t: n for t, n, _ in read_taxdump_names(need) if n})
    stats = continent_taxonomy_stats(labels, sk, hum, cs, tx, mi_names)
    ann = json.loads(path.read_text())
    for c in ann["continents"]:
        cid = int(c["id"])
        if cid in stats:
            if int(c["stats"].get("count", -1)) != int((labels == cid).sum()):
                raise RuntimeError(f"continent {cid}: count mismatch vs spectral_cluster16.u8")
            c.setdefault("stats", {}).update(stats[cid])
    ann["taxonomy_method"] = ("pct_bacteria/archaea/eukaryota/unknown_kingdom, n_human, median_cluster_size and "
                              "top_organisms are exact over every continent member, from afdb_2m_taxonomy.npz "
                              "(per-protein NCBI taxid from PDB ORGANISM_TAXID; cluster_size = AFDB/Foldseek "
                              "cluster size) and NCBI names.dmp. top_organisms skips generic/unclassified names "
                              "('... bacterium', 'sp.', 'uncultured').")
    text = json.dumps(ann, indent=1, ensure_ascii=False) + "\n"
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    tmp.write_text(text)
    os.chmod(tmp, st0.st_mode & 0o777)
    tmps = [tmp]
    try:
        for p in links[1:]:
            t2 = p.with_name(f".{p.name}.tmp{os.getpid()}")
            if t2.exists():
                t2.unlink()
            os.link(tmp, t2)
            tmps.append(t2)
        for t2, p in zip(tmps, links):
            os.replace(t2, p)
    finally:
        for t2 in tmps:
            if t2.exists():
                t2.unlink()
    return stats


def _taxid_names_from_sqlite(db: Path) -> dict[int, str]:
    try:
        con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        try:
            return {int(t): n for t, n in con.execute("SELECT taxid, name FROM taxa WHERE name IS NOT NULL")}
        finally:
            con.close()
    except sqlite3.Error:
        return {}


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("ingest")
    a.add_argument("tsv", type=Path)
    a.add_argument("--atlas-dir", type=Path, default=DEFAULT_ATLAS_DIR)
    a.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    a.add_argument(
        "--meta",
        type=Path,
        default=Path(
            os.environ.get(
                "AFDB_META",
                str(Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect")) / "db" / "afdb_cluster_2m_0p_careflect.meta"),
            )
        ),
    )
    e = sub.add_parser("enrich-continents")
    e.add_argument("--atlas-dir", type=Path, default=DEFAULT_ATLAS_DIR)
    e.add_argument("--link", type=Path, action="append", default=[],
                   help="other hardlinked copies to keep on the same inode")
    args = ap.parse_args(argv)
    if args.cmd == "ingest":
        base = MetaBase(args.meta)
        mi = MetaIndex(args.atlas_dir, args.pdb_dir, base)
        t0 = time.time()
        n = mi.ingest_tsv(args.tsv)
        print(json.dumps({"ingested": n, "seconds": round(time.time() - t0, 2), "db": str(mi.db_path)}))
        return 0
    if args.cmd == "enrich-continents":
        stats = enrich_continent_annotations(args.atlas_dir, args.link)
        print(json.dumps({str(k): {kk: v[kk] for kk in ("pct_bacteria", "pct_eukaryota", "n_human", "top_organisms")}
                          for k, v in stats.items()}, indent=1))
        return 0
    return 2


class MetaBase:
    """Minimal stand-in for server.Base (N, name, lookup, prefix) read straight from a 0PDBv4 .meta file."""

    def __init__(self, meta_path: Path) -> None:
        import struct

        mm = np.memmap(meta_path, dtype=np.uint8, mode="r")
        (magic, n, _na, _d, _t, _tr, _ml, hash_cap, names_bytes) = struct.unpack_from("<8sIIIIQIIQ", bytes(mm[:64]), 0)
        if magic[:6] != b"0PDBv4":
            raise RuntimeError("bad meta magic")
        self.N = int(n)
        dt = np.dtype([("res_off", "<u8"), ("name_off", "<u4"), ("name_len", "<u2"), ("L", "<u2"),
                       ("flags", "<u4"), ("p0", "<u4"), ("p1", "<u4"), ("p2", "<u4")])
        doms = np.frombuffer(mm, dtype=dt, count=self.N, offset=64)
        off0 = 64 + self.N * 32 + int(hash_cap) * 8
        blob = bytes(mm[off0:off0 + int(names_bytes)])
        offs, lens = doms["name_off"].astype(np.int64), doms["name_len"].astype(np.int64)
        self.names = np.array([blob[o:o + n_] for o, n_ in zip(offs.tolist(), lens.tolist())], dtype=object)
        self._idx = {s.decode(): i for i, s in enumerate(self.names)}
        self._sorted = sorted(self._idx)

    def name(self, i: int) -> str:
        return self.names[int(i)].decode()

    def lookup(self, acc: str) -> int | None:
        return self._idx.get(acc.strip().upper())

    def prefix(self, pre: str, limit: int) -> np.ndarray:
        import bisect

        key = pre.strip().upper()
        if not key:
            return np.zeros(0, np.int64)
        lo = bisect.bisect_left(self._sorted, key)
        out = []
        for k in range(lo, min(len(self._sorted), lo + limit)):
            if not self._sorted[k].startswith(key):
                break
            out.append(self._idx[self._sorted[k]])
        return np.array(out, dtype=np.int64)


if __name__ == "__main__":
    raise SystemExit(main())
