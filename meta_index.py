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
  python meta_index.py enrich-annotations TSV            bulk-import titles, genes and aliases
  python meta_index.py enrich-continents [--atlas-dir DIR] add whole-continent taxonomy stats
"""
from __future__ import annotations

import csv
import gzip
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
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait
from contextlib import closing, contextmanager
from functools import lru_cache
from http.client import HTTPException
from pathlib import Path
from typing import Iterator, NamedTuple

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
REMOTE_RESPONSE_MAX = 2 * 1024 * 1024
FUNCTION_NOTE_MAX = 320
SCHEMA_VERSION = "2"
ALIAS_MAX = 400

COMMUNITY_ANNOTATIONS = Path(
    os.environ.get(
        "AFDB_COMMUNITY_ANNOTATIONS",
        str(Path(__file__).resolve().parent / "data" / "community_annotations.tsv"),
    )
)

# Authority breaks ties between equally specific titles.
SOURCE_RANK = {"curated": 7, "uniprot": 6, "community": 6, "pgap": 5, "uniprot_search": 4,
               "pdb": 3, "scan": 3, "pgap_family": 3, "interpro": 3, "interpro_domain": 2,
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


_UNCERTAIN = re.compile(r"^(?:(?:putative|probable|predicted|possible)\s+)+", re.I)
_UNCHARACTERIZED_FAMILY_ID = re.compile(r"\b(?:duf|upf)[ -]?\d+\b", re.I)
_PLACEHOLDER = re.compile(
    r"(?:none|(?:conserved )?(?:unknown|uncharacteri[sz]ed|hypothetical)(?: (?:conserved )?protein)?"
    r"|(?:protein|domain) of unknown function(?: (?:duf|upf)[ -]?\d+)?"
    r"|(?:protein )?(?:duf|upf)[ -]?\d+(?: protein)?)",
)
_DOMAIN = re.compile(
    r"(?:(?:.*\b)?(?:domain(?:[ -]containing)?|repeat(?:[ -]containing)?|motif|zinc[ -]finger)"
    r"(?: protein)?|uncharacteri[sz]ed (?:domain|repeat|motif|family)(?: protein)?|"
    r"(?:[a-z0-9\-]+ )?family protein)",
)
_BROAD_CLASS = (
    r"endonuclease|exonuclease|nuclease|ribonuclease|transposase|hydrolase|transferase|kinase|"
    r"peptidase|protease|oxidoreductase|methyltransferase|atpase|gtpase|helicase|ligase|"
    r"isomerase|lyase|phosphatase|phosphoesterase|esterase|reductase|dehydrogenase|synthase|synthetase|"
    r"transporter|receptor|transcriptional regulator|membrane protein|secreted protein|"
    r"binding protein|transport protein|regulatory protein|protein|enzyme"
)
_BARE_CLASS = re.compile(
    rf"(?:(?:hnh|ruvc|ab|sdr|serine|cysteine|metallo|type [ivx]+|[a-z0-9]+ family) )?(?:{_BROAD_CLASS})|"
    rf"[a-z]+(?:ase|ases)"
)
_QUALIFIED_CLASS = re.compile(rf".+(?:-associated|-dependent|-guided|-specific) (?:{_BROAD_CLASS})")


@lru_cache(maxsize=16384)
def title_specificity(title: str | None) -> int:
    """Score a display title by its functional, family and naming cues."""
    raw, _ = _split_primary_and_aliases(title)
    name = _UNCERTAIN.sub("", raw).lower()
    if not name or _PLACEHOLDER.fullmatch(name):
        return 0
    if _DOMAIN.fullmatch(name):
        return 20
    if _BARE_CLASS.fullmatch(name):
        return 40
    if re.search(r"\b(?:like|homolog(?:ue)?|family element|family protein)\b|\bfamily$", name):
        return 60
    if name != raw.lower():
        return 50 if len(name.split()) <= 3 else 60
    if len(name.split()) == 1 or _QUALIFIED_CLASS.fullmatch(name):
        return 60
    return 80


def choose_best_title(current_title: str | None, current_source: str | None,
                      new_title: str | None, new_source: str | None) -> tuple[str, str]:
    """Prefer informative titles and use source authority (and length on same-source ties) to break ties."""
    old_score, new_score = title_specificity(current_title), title_specificity(new_title)
    old_rank, new_rank = SOURCE_RANK.get(current_source, 1), SOURCE_RANK.get(new_source, 1)
    if not new_title:
        return current_title or "", current_source or ""
    # A bare domain signature should only upgrade uncharacterized / domain-containing titles.
    if new_source == "interpro_domain" and current_title and old_score > 20:
        return current_title, current_source or ""
    if not current_title or (new_score > old_score and new_source in SOURCE_RANK):
        return new_title, new_source or ""
    if new_score == old_score:
        if new_rank > old_rank:
            return new_title, new_source or ""
        if new_rank == old_rank:
            # Keep an already-specific protein title over a broad family/InterPro label on score ties.
            if current_source in ("scan", "pdb") and new_source in ("interpro", "pgap_family"):
                return current_title, current_source
            if new_source != current_source or (len(new_title.split()), len(new_title)) >= (
                len(current_title.split()), len(current_title)
            ):
                return new_title, new_source or ""
    return current_title or "", current_source or ""


def _split_primary_and_aliases(raw_name: str | None) -> tuple[str, list[str]]:
    """Extract trailing parenthetical names while preserving parentheses within the title."""
    name = (raw_name or "").strip()
    if not name.endswith(")"):
        return name, []
    s = name
    aliases = []
    while s.endswith(")"):
        depth = 0
        for k in range(len(s) - 1, -1, -1):
            depth += {")": 1, "(": -1}.get(s[k], 0)
            if depth == 0:
                break
        if depth or k <= 0 or not s[k - 1].isspace():
            break
        synonym = s[k + 1:-1].strip()
        if synonym:
            aliases.append(synonym)
        s = s[:k].rstrip()
    return s or name, aliases[::-1]


def _alias_parts(aliases: str | None) -> list[str]:
    return [part.strip() for part in re.split(r"[|;]", aliases) if part.strip()] if aliases else []


def _merge_aliases(title: str, candidates: list[str]) -> str | None:
    seen = {title.casefold()}
    aliases = []
    length = 0
    for candidate in candidates:
        for alias in _alias_parts(candidate):
            key = alias.casefold()
            size = len(alias) + bool(aliases) * 3
            if key in seen or length + size > ALIAS_MAX:
                continue
            if title_specificity(alias) == 0 and not _UNCHARACTERIZED_FAMILY_ID.search(alias):
                continue
            seen.add(key)
            aliases.append(alias)
            length += size
    return " | ".join(aliases) or None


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


class _SearchRow(NamedTuple):
    acc: str
    title: str
    gene: str
    organism: str
    aliases: list[str]
    ncbifam: set[str]
    interpro: set[str]


def _matches_tokens(tokens: list[str], text: str) -> bool:
    words = re.findall(r"[^\W_]+", text.casefold())
    return all(any(word.startswith(token) for word in words) for token in tokens)


def _consensus_xref(rows: list[_SearchRow], tokens: list[str]) -> str | None:
    matched = [row for row in rows if _matches_tokens(tokens, " ".join((row.title, row.gene, *row.aliases)))]
    for database, threshold in (("ncbifam", 30), ("interpro", 40)):
        support = Counter(xref for row in matched for xref in getattr(row, database))
        eligible = [xref for xref, count in support.items() if count >= 2 and 100 * count >= threshold * len(matched)]
        if eligible:
            if database == "ncbifam":
                best = min(eligible, key=lambda xref: (-support[xref], xref))
            else:
                # Prefer a narrower match within the returned sample, then greater query support.
                prevalence = Counter(xref for row in rows for xref in row.interpro)
                best = min(eligible, key=lambda xref: (prevalence[xref], -support[xref], xref))
            return f"xref:{database}-{best}"
    return None


_PROTEIN_COLUMNS = "dom_id, uniprot, title, gene, organism, function_note, source"
_UPSERT_SQL = f"""
INSERT INTO proteins({_PROTEIN_COLUMNS}, aliases)
VALUES(?, ?, ?, ?, ?, ?, ?, ?)
ON CONFLICT(dom_id) DO UPDATE SET
  uniprot = excluded.uniprot, title = excluded.title, gene = excluded.gene,
  organism = excluded.organism, function_note = excluded.function_note,
  source = excluded.source, aliases = excluded.aliases
"""

_FTS_COLUMNS = ("uniprot", "title", "gene", "organism", "aliases")
_FTS_FIELDS = ", ".join(_FTS_COLUMNS)
_FTS_CREATE = (f"CREATE VIRTUAL TABLE proteins_fts USING fts5({_FTS_FIELDS}, "
               "content='proteins', content_rowid='dom_id', tokenize='unicode61')")
_FTS_REBUILD = "INSERT INTO proteins_fts(proteins_fts) VALUES('rebuild')"
_FTS_INSERT = (f"INSERT INTO proteins_fts(rowid, {_FTS_FIELDS}) "
               f"VALUES (new.dom_id, {', '.join('new.' + c for c in _FTS_COLUMNS)});")
_FTS_DELETE = (f"INSERT INTO proteins_fts(proteins_fts, rowid, {_FTS_FIELDS}) "
               f"VALUES ('delete', old.dom_id, {', '.join('old.' + c for c in _FTS_COLUMNS)});")
_FTS_TRIGGERS = {
    "proteins_ai": f"AFTER INSERT ON proteins BEGIN {_FTS_INSERT} END",
    "proteins_ad": f"AFTER DELETE ON proteins BEGIN {_FTS_DELETE} END",
    "proteins_au": f"AFTER UPDATE ON proteins BEGIN {_FTS_DELETE} {_FTS_INSERT} END",
}


def _create_fts_triggers(con: sqlite3.Connection) -> None:
    for name, definition in _FTS_TRIGGERS.items():
        con.execute(f"CREATE TRIGGER {name} {definition}")


def _drop_fts_triggers(con: sqlite3.Connection) -> None:
    for name in _FTS_TRIGGERS:
        con.execute(f"DROP TRIGGER IF EXISTS {name}")


def _protein_columns(con: sqlite3.Connection) -> set[str]:
    return {row[1] for row in con.execute("PRAGMA table_info(proteins)")}


def _init_schema(con: sqlite3.Connection, *, defer_fts: bool = False) -> bool:
    """Create or migrate the schema inside the caller's write transaction."""
    columns = _protein_columns(con)
    if "aliases" in columns:
        return False
    if columns:
        con.execute("ALTER TABLE proteins ADD COLUMN aliases TEXT")
        _drop_fts_triggers(con)
        con.execute("DROP TABLE IF EXISTS proteins_fts")
    else:
        con.execute("CREATE TABLE proteins(dom_id INTEGER PRIMARY KEY, uniprot TEXT, title TEXT, gene TEXT, "
                    "organism TEXT, function_note TEXT, source TEXT, aliases TEXT)")
    con.execute("CREATE TABLE IF NOT EXISTS taxa(taxid INTEGER PRIMARY KEY, name TEXT, common TEXT)")
    con.execute("CREATE TABLE IF NOT EXISTS kv(key TEXT PRIMARY KEY, value TEXT)")
    con.execute(_FTS_CREATE)
    if not defer_fts:
        _create_fts_triggers(con)
        if columns:
            con.execute(_FTS_REBUILD)
    if columns:
        con.execute("DELETE FROM kv WHERE key='community_sha'")
    con.execute("INSERT OR REPLACE INTO kv(key, value) VALUES('schema_version', ?)", (SCHEMA_VERSION,))
    return True


def _open_writable_db(path: Path, *, init_schema: bool = True) -> sqlite3.Connection:
    con = sqlite3.connect(str(path), check_same_thread=False, timeout=5.0)
    try:
        con.execute("PRAGMA journal_mode=WAL")
        con.execute("PRAGMA synchronous=NORMAL")
        if init_schema and "aliases" not in _protein_columns(con):
            with con:
                con.execute("BEGIN IMMEDIATE")
                _init_schema(con)
    except sqlite3.Error:
        con.close()
        raise
    return con


def _is_readonly_error(exc: sqlite3.OperationalError) -> bool:
    return (getattr(exc, "sqlite_errorcode", 0) & 255) == sqlite3.SQLITE_READONLY or "readonly" in str(exc).lower()


def _select_proteins(con: sqlite3.Connection, ids: list[int], aliases: bool = False) -> dict[int, tuple]:
    rows = {}
    columns = _PROTEIN_COLUMNS + (", aliases" if aliases else "")
    for start in range(0, len(ids), 900):
        chunk = ids[start:start + 900]
        query = f"SELECT {columns} FROM proteins WHERE dom_id IN ({','.join('?' * len(chunk))})"
        rows.update((row[0], row) for row in con.execute(query, chunk))
    return rows


def _merge_protein(old: tuple, incoming: tuple) -> tuple:
    i, acc, raw_title, gene, organism, note, source, *alias_fields = incoming
    title, synonyms = _split_primary_and_aliases(raw_title)
    old_title, old_source = old[2], old[6]
    best_title, best_source = choose_best_title(old_title, old_source, title, source)
    authority = SOURCE_RANK.get(source, 1) >= SOURCE_RANK.get(old_source, 1)
    aliases = old[7]
    if old_title != best_title or (title and title != best_title) or synonyms or any(alias_fields):
        aliases = _merge_aliases(best_title, [old_title, *alias_fields, *synonyms, aliases, title])
    if aliases is None and source == "uniprot" and alias_fields:
        # An empty string records a name payload with no additional aliases.
        aliases = ""
    return (i, acc or old[1], best_title or None,
            gene if gene and (not old[3] or authority) else old[3],
            organism if organism and (not old[4] or authority) else old[4],
            note if note and (not old[5] or (note != "none" and (old[5] == "none" or authority))) else old[5],
            best_source or source, aliases)


def _write_proteins(con: sqlite3.Connection, rows: list[tuple], stats: dict | None = None) -> dict[int, tuple]:
    existing = _select_proteins(con, list(dict.fromkeys(row[0] for row in rows)), aliases=True)
    merged = {}
    empty = (None,) * 8
    for row in rows:
        i = row[0]
        old = merged.get(i, existing.get(i, empty))
        if stats is not None and old[1] and old[1].upper() != row[1]:
            raise ValueError(f"UniProt accession {row[1]} conflicts with {old[1]} at domain ID {i}")
        new = merged[i] = _merge_protein(old, row)
        if stats is not None:
            stats["titles_upgraded"] += bool(new[2] and new[2] != old[2])
            stats["genes_added"] += bool(new[3] and not old[3])
            if new[7] != old[7]:
                before = {alias.casefold() for alias in _alias_parts(old[7])}
                stats["aliases_added"] += sum(alias.casefold() not in before for alias in _alias_parts(new[7]))
    con.executemany(_UPSERT_SQL, (row for i, row in merged.items() if row != existing.get(i)))
    return merged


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
    def __init__(self, atlas_dir: Path, pdb_dir: Path, base, *, read_only: bool = False) -> None:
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
        self._remote_inflight: dict[str, threading.Event] = {}
        self._remote_cache: dict[str, tuple[float, bytes | None]] = {}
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
            if not read_only and not self.db_path.exists() and src_db.exists():
                self.db_path.parent.mkdir(parents=True, exist_ok=True)
                tmp_db = self.db_path.with_suffix(".sqlite.tmp")
                shutil.copy2(src_db, tmp_db)
                os.replace(tmp_db, self.db_path)
        else:
            self.db_path = src_db
        self._read_uri = f"file:{urllib.parse.quote(str(self.db_path.absolute()), safe='/')}?mode=ro"
        self._read_only = read_only or (self.db_path.exists() and (
            not os.access(self.db_path, os.W_OK) or not os.access(self.db_path.parent, os.W_OK)))
        if not self._read_only:
            try:
                if override_db:
                    self.db_path.parent.mkdir(parents=True, exist_ok=True)
                self.con = _open_writable_db(self.db_path)
            except sqlite3.OperationalError as exc:
                if not _is_readonly_error(exc):
                    raise
                self._read_only = True
        if self._read_only:
            self.con = sqlite3.connect(self._read_uri, uri=True, check_same_thread=False, timeout=5.0)
        self._has_aliases = not self._read_only or "aliases" in _protein_columns(self.con)

        # ---- taxid -> scientific name (cached in SQLite after one names.dmp pass)
        self.taxid_names: dict[int, str] = {}
        self.taxid_common: dict[int, str] = {}
        self._load_taxa()
        self._taxa_lower = sorted(((n.lower(), t) for t, n in self.taxid_names.items()))
        self._common_lower = sorted(((n.lower(), t) for t, n in self.taxid_common.items()))

        # ---- seed on first creation
        with self._read_con() as con:
            n_rows = con.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
        if not self._read_only:
            if n_rows < 1000:
                self.load_info["seeded"] = self._seed()
            self.load_info["community_synced"] = self._sync_community_annotations()
            with self._read_con() as con:
                n_rows = con.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
        self.load_info["n_cached"] = n_rows
        self.load_s = time.time() - t0
        self.load_info["load_s"] = round(self.load_s, 3)

    # ------------------------------------------------------------------ taxonomy
    def _load_taxa(self) -> None:
        with self._read_con() as con:
            rows = con.execute("SELECT taxid, name, common FROM taxa").fetchall()
        need = set(int(t) for t in np.unique(self.taxid)) if self.has_taxonomy else set()
        need.discard(0)
        have = {int(r[0]) for r in rows}
        if need and not need <= have and not self._read_only:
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

    def _upsert(self, rows: list[tuple]) -> dict[int, tuple]:
        """Merge rows with an optional aliases field after source."""
        if not rows or self._read_only:
            return {}
        with self._lock, self.con:
            self.con.execute("BEGIN IMMEDIATE")
            return _write_proteins(self.con, rows)

    def _fetch_rows(self, ids: list[int], *, aliases: bool = False) -> dict[int, tuple]:
        if not ids:
            return {}
        with self._read_con() as con:
            return _select_proteins(con, [int(i) for i in ids], aliases=aliases and self._has_aliases)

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
        deadline = time.monotonic() + min(timeout_s, REMOTE_TIMEOUT_S)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "*/*"})
        if not self._remote_sem.acquire(timeout=max(0, min(REMOTE_WAIT_S, timeout_s))):
            return None
        try:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                return None
            with urllib.request.urlopen(req, timeout=remaining) as r:
                body = r.read(REMOTE_RESPONSE_MAX + 1)
                return body if len(body) <= REMOTE_RESPONSE_MAX else None
        finally:
            self._remote_sem.release()

    def _remote_request(self, url: str, timeout_s: float) -> tuple[bytes | None, bool]:
        """Cache results by URL and coalesce concurrent requests for the same resource."""
        key = url.casefold()
        with self._remote_lock:
            cached = self._remote_cache.get(key)
            if cached and cached[0] > time.monotonic():
                return cached[1], False
            pending = self._remote_inflight.get(key)
            if pending is None:
                self._remote_inflight[key] = threading.Event()
        if pending is not None:
            if pending.wait(timeout=min(REMOTE_WAIT_S, timeout_s)):
                with self._remote_lock:
                    cached = self._remote_cache.get(key)
                if cached:
                    return cached[1], False
            return None, False

        body = None
        try:
            body = self._http_get(url, min(timeout_s, REMOTE_TIMEOUT_S))
        except (OSError, HTTPException, ValueError):
            pass
        finally:
            now = time.monotonic()
            with self._remote_lock:
                self._remote_cache.pop(key, None)
                if len(self._remote_cache) >= 512:
                    self._remote_cache.pop(next(iter(self._remote_cache)))
                self._remote_cache[key] = (now + (REMOTE_TTL_S if body is not None else REMOTE_FAIL_TTL_S), body)
                self._remote_inflight.pop(key).set()
        return body, body is not None

    def _fetch_uniprot(self, acc: str, timeout_s: float) -> dict | None:
        fields = "accession,protein_name,gene_names,organism_name,cc_function,xref_interpro,xref_ncbifam"
        url = f"{UNIPROT_REST}/{acc}.json?" + urllib.parse.urlencode({"fields": fields})
        body, _ = self._remote_request(url, timeout_s)
        try:
            data = json.loads(body) if body is not None else None
        except ValueError:
            return None
        return data if isinstance(data, dict) else None

    def fetch_uniprot_entry(self, dom_id: int, uniprot: str, timeout_s: float = 2.5) -> dict:
        i = int(dom_id)
        r = self._fetch_rows([i], aliases=True).get(i)
        if r and not self._has_aliases:
            r = (*r, None)
        cached = r and (r[6] == "uniprot" or r[5] not in (None, ""))
        refresh_names = cached and r[6] == "uniprot" and not self._read_only and r[7] is None
        fallback = {"title": _out(r[2]) if r else "", "gene": _out(r[3]) if r else "",
                    "organism": (_out(r[4]) if r else "") or self._organism_for(i),
                    "function_note": _out(r[5]) if cached else "",
                    "source": (r[6] or "cache") if cached else "unavailable"}
        if cached and not refresh_names:
            return fallback
        acc = (uniprot or self._acc(i) or "").strip().upper()
        m = _AF_ID_RE.match(acc)
        if m:
            acc = m.group(1)
        if not _ACC_RE.match(acc):
            return fallback
        data = self._fetch_uniprot(acc, timeout_s)
        if data is None:
            return fallback

        pd = data.get("proteinDescription") or {}
        entry_names = [pd.get("recommendedName") or {}, *(pd.get("alternativeNames") or []),
                       *(pd.get("submissionNames") or [])]
        candidates = [((name.get("fullName") or {}).get("value"), "uniprot") for name in entry_names]
        aliases = [short["value"] for name in entry_names for short in name.get("shortNames") or []
                   if short.get("value")]
        for xref in data.get("uniProtKBCrossReferences") or []:
            source = {"ncbifam": "pgap", "interpro": "interpro"}.get((xref.get("database") or "").lower())
            if source:
                for prop in xref.get("properties") or []:
                    if prop.get("key") in ("EntryName", "Description") and prop.get("value"):
                        name = " ".join(prop["value"].replace("_", " ").split())
                        if name and name[0].islower() and (len(name) == 1 or not (name[1].isupper() or name[1].isdigit())):
                            if not name.startswith(("dsRNA", "ssDNA", "ssRNA", "dsDNA")):
                                name = name[0].upper() + name[1:]
                        candidates.append((name, source))

        title, source = "", ""
        for raw, origin in reversed(candidates):
            name, synonyms = _split_primary_and_aliases(raw)
            title, source = choose_best_title(title, source, name, origin)
            aliases.extend([name, *synonyms])
        genes = []
        for entry in data.get("genes") or []:
            name = (entry.get("geneName") or {}).get("value")
            if name:
                genes.append(name)
            aliases.extend(syn["value"] for syn in entry.get("synonyms") or [] if syn.get("value"))
        gene = genes[0] if genes else None
        aliases.extend(genes[1:])
        if gene and r and r[3] and r[3].casefold() != gene.casefold():
            aliases.extend([r[3], gene])
        organism = (data.get("organism") or {}).get("scientificName") or self._organism_for(i)
        texts = [text["value"] for comment in data.get("comments") or [] if comment.get("commentType") == "FUNCTION"
                 for text in comment.get("texts") or [] if text.get("value")]
        note = _clean_function(" ".join(texts)) if texts else ""
        row = (i, acc, title, gene, organism, note or "none", source or "uniprot", " | ".join(aliases))
        merged = self._upsert([row]).get(i)
        if merged is None:
            merged = _merge_protein(r or (None,) * 8, row)
        return {"title": _out(merged[2]), "gene": _out(merged[3]), "organism": _out(merged[4]),
                "function_note": _out(merged[5]), "source": merged[6]}

    def _uniprot_search_rows(self, query: str, timeout_s: float) -> tuple[list[_SearchRow], bool]:
        fields = "accession,protein_name,gene_primary,organism_name,xref_ncbifam,xref_interpro"
        params = {"query": f"{query} AND (database:alphafolddb)", "fields": fields, "format": "tsv", "size": "500"}
        url = f"{UNIPROT_REST}/search?" + urllib.parse.urlencode(params)
        body, fresh = self._remote_request(url, timeout_s)
        if body is None:
            return [], False
        lines = iter(body.decode("utf-8", "replace").splitlines())
        next(lines, None)
        rows = {}
        for line in lines:
            fields = [value.strip() for value in line.split("\t")]
            if len(fields) < 4 or not fields[0]:
                continue
            acc, raw_title, gene, organism = fields[:4]
            title, aliases = _split_primary_and_aliases(raw_title)
            ncbifam, interpro = (fields[4:] + ["", ""])[:2]
            rows[acc] = _SearchRow(acc, title, gene, organism, aliases,
                                   set(re.findall(r"\bNF\d+\b", ncbifam)),
                                   set(re.findall(r"\bIPR\d+\b", interpro)))
        return list(rows.values()), fresh

    def _remote_search(self, q: str, timeout_s: float = 3.0, *, limit: int = 20) -> tuple[list[tuple[int, str]], bool]:
        """Find catalog members directly or through a shared UniProt family and index their aliases."""
        safe = re.sub(r"\s+", " ", re.sub(r"[^\w\s\-.']", " ", q)).strip()
        tokens = re.findall(r"[^\W_]+", safe.casefold())
        if not tokens or timeout_s <= 0:
            return [], False
        deadline = time.monotonic() + timeout_s
        fields = [f'protein_name:"{safe}"', f'organism_name:"{safe}"']
        if " " not in safe:
            fields.insert(1, f'gene:"{safe}"')
        direct, fresh = self._uniprot_search_rows(f"({' OR '.join(fields)})", timeout_s)
        hits = {}
        rows = []

        def add(row: _SearchRow, dom_id: int, bridge: bool = False) -> None:
            hits[dom_id] = "uniprot_xref" if bridge else "uniprot_remote"
            aliases = [safe, *row.aliases] if bridge else row.aliases
            rows.append((dom_id, row.acc, row.title, next(iter(row.gene.split()), None),
                         self._organism_for(dom_id, row.organism), None, "uniprot_search", " | ".join(aliases)))

        for row in direct:
            i = self._lookup(row.acc)
            if i is not None and _matches_tokens(tokens, " ".join((row.title, row.gene, row.organism, *row.aliases))):
                add(row, i)
        remaining = deadline - time.monotonic()
        if len(hits) < min(limit, 5) and remaining > 0 and (xref := _consensus_xref(direct, tokens)):
            related, related_fresh = self._uniprot_search_rows(xref, remaining)
            fresh = fresh or related_fresh
            for row in related:
                i = self._lookup(row.acc)
                if i is not None and i not in hits:
                    add(row, i, bridge=True)
        self._upsert(rows)
        return list(hits.items()), fresh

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
                    if len(probe) == 1 or len(probe) > 25000:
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
                            "  SELECT rowid, bm25(proteins_fts, 10.0, 5.0, 8.0, 1.0, 3.0) AS r "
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
            remote, _ = self._remote_search(q, limit=limit)
            for i, match_source in remote:
                add(i, match_source)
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


def enrich_annotations(tsv: Path, db: Path, base: MetaBase | None = None, *, batch_size: int = 20000) -> dict:
    """Apply annotations and rebuild FTS in one transaction, using bounded batches in memory."""
    start = time.monotonic()
    columns = {"dom_id", "uniprot", "title", "gene", "aliases", "source"}
    stats = {"rows_read": 0, "titles_upgraded": 0, "aliases_added": 0, "genes_added": 0, "by_source": {}}
    by_source: Counter[str] = Counter()
    open_tsv = gzip.open if tsv.suffix == ".gz" else open
    with open_tsv(tsv, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if missing := columns.difference(reader.fieldnames or []):
            raise ValueError(f"Missing TSV columns: {', '.join(sorted(missing))}")
        with closing(_open_writable_db(db, init_schema=False)) as con, con:
            con.execute("BEGIN IMMEDIATE")
            schema_changed = _init_schema(con, defer_fts=True)
            _drop_fts_triggers(con)
            changes = con.total_changes
            batch = []
            for record in reader:
                stats["rows_read"] += 1
                try:
                    i = int(record["dom_id"])
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"Invalid dom_id at TSV line {reader.line_num}") from exc
                acc = (record["uniprot"] or "").strip().upper()
                if not 0 <= i < 2**63 or not acc or (base is not None and base.lookup(acc) != i):
                    raise ValueError(f"Invalid dom_id or UniProt accession at TSV line {reader.line_num}")
                source = (record["source"] or "").strip().lower()
                if not source:
                    raise ValueError(f"Missing source at TSV line {reader.line_num}")
                by_source[source] += 1
                batch.append((i, acc, (record["title"] or "").strip(), (record["gene"] or "").strip(),
                              None, None, source, record["aliases"]))
                if len(batch) >= batch_size:
                    _write_proteins(con, batch, stats)
                    batch.clear()
            if batch:
                _write_proteins(con, batch, stats)
            if schema_changed or con.total_changes != changes:
                con.execute(_FTS_REBUILD)
            _create_fts_triggers(con)
    stats["by_source"] = dict(by_source)
    stats["seconds"] = round(time.monotonic() - start, 3)
    return stats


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
    b = sub.add_parser("enrich-annotations")
    b.add_argument("tsv", type=Path)
    b.add_argument("--atlas-dir", type=Path, default=DEFAULT_ATLAS_DIR)
    b.add_argument("--meta", type=Path, help="validate accessions and domain IDs against this catalog")
    b.add_argument("--db", type=Path, help="override the metadata database path")
    b.add_argument("--receipt", type=Path, help="also write the JSON receipt to this path")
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
    if args.cmd == "enrich-annotations":
        db = args.db or args.atlas_dir / "protein_meta.sqlite"
        if args.receipt and args.receipt.resolve() in {args.tsv.resolve(), db.resolve()}:
            b.error("the receipt path must differ from the database and input paths")
        base = MetaBase(args.meta) if args.meta else None
        try:
            receipt = json.dumps(enrich_annotations(args.tsv, db, base))
        except ValueError as exc:
            b.error(str(exc))
        if args.receipt:
            args.receipt.write_text(receipt + "\n", encoding="utf-8")
        print(receipt)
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
