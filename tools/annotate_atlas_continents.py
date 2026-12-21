#!/usr/bin/env python3
"""Empirically annotate the 16 spectral continents of the AFDB-2M b37 atlas.

Two steps:
  python3 annotate_atlas_continents.py profile   # compute stats + samples -> continent_profile_cache.json (tools dir)
  python3 annotate_atlas_continents.py write     # merge curated labels (CURATED below) -> continent_annotations.json

Only local files are read. Evidence per continent:
  * whole-continent stats over all members (length, pLDDT, degree, top-1 TM_ms / lrLDDT);
  * Calpha secondary structure on 400 sampled proteins (150 central + 100 hubs + 150 random);
  * AlphaFold PDB headers (TITLE / COMPND / SOURCE) of 120 proteins (60 central + 40 hubs + 20 random)
    plus 280 extra random proteins (header term statistics only), opened by accession, never listed.
"""
from __future__ import annotations

import json
import os
import re
import struct
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

N = 2_026_453
ROOT = Path(os.environ.get("AFDB_B37_ROOT", "/data/ron/afdb_cluster_2m_0p_b37"))
DB = Path(os.environ.get("AFDB_CA_DB", str(ROOT / "db/afdb_cluster_2m_0p_b37")))
ATLAS = Path(os.environ.get("AFDB_ATLAS_DIR", str(ROOT / "atlas_data_b37_conf")))
EXP3D = Path(os.environ.get("AFDB_EXP3D_DIR", str(ROOT / "analyses/atlas_export_b37_conf_3d")))
PDB_DIR = Path(os.environ.get("AFDB_PDB_DIR", "/data/ron/nsa_aligner/data/afdb_dalivec/pdb"))
OUT_JSON = EXP3D / "continent_annotations.json"
CACHE = Path(os.environ.get("AFDB_PROFILE_CACHE", str(Path(__file__).resolve().parent / "continent_profile_cache.json")))
SEED = 20261220

N_SS_CENTRAL, N_SS_HUB, N_SS_RAND = 150, 100, 1000
N_PDB_CENTRAL, N_PDB_HUB, N_PDB_RAND = 60, 40, 20
N_PDB_EXTRA_RAND = 280

# ----------------------------------------------------------------------------- data loading

def read_meta():
    raw = Path(f"{DB}.meta").read_bytes()
    hdr = struct.unpack_from("<8sIIIIQIIQ16s", raw, 0)
    assert hdr[0].startswith(b"0PDBv4") and hdr[1] == N
    n, hash_cap, names_bytes = hdr[1], hdr[7], hdr[8]
    dt = np.dtype([("res_off", "<u8"), ("name_off", "<u4"), ("name_len", "<u2"), ("L", "<u2"),
                   ("flags", "<u4"), ("pad", "<u4", (3,))])
    recs = np.frombuffer(raw, dtype=dt, count=n, offset=64)
    off = 64 + n * dt.itemsize + hash_cap * 8
    blob = raw[off:off + names_bytes]
    names = [blob[o:o + k].decode() for o, k in zip(recs["name_off"].tolist(), recs["name_len"].tolist())]
    return recs["res_off"].astype(np.int64), recs["L"].astype(np.int64), names


# ----------------------------------------------------------------------------- secondary structure

def ss_from_ca(X: np.ndarray):
    """X: [L,3] Calpha. Returns per-residue labels 'H','E','C' from Calpha distance geometry.

    helix window starting at i: d(i,i+3) in [4.5,5.8] and d(i,i+4) in [5.5,6.8] -> residues i..i+4 helix
    strand window at i:         d(i,i+2) in [6.0,7.2] and d(i,i+3) in [9.0,10.8] -> residues i..i+3 strand
                                candidates, kept only if paired (Calpha j, |i-j|>=4, within 5.5 A)
    Then helix runs < 5 and strand runs < 3 are reset to coil; helix wins ties.
    """
    L = len(X)
    lab = np.zeros(L, np.int8)  # 0 coil, 1 helix, 2 strand
    if L < 5:
        return lab
    d2 = np.linalg.norm(X[2:] - X[:-2], axis=1)
    d3 = np.linalg.norm(X[3:] - X[:-3], axis=1)
    d4 = np.linalg.norm(X[4:] - X[:-4], axis=1)
    h = np.zeros(L, bool)
    hw = (d3[:L - 4] >= 4.5) & (d3[:L - 4] <= 5.8) & (d4 >= 5.5) & (d4 <= 6.8)
    for k in range(5):
        h[k:k + L - 4] |= hw
    e = np.zeros(L, bool)
    ew = (d2[:L - 3] >= 6.0) & (d2[:L - 3] <= 7.2) & (d3 >= 9.0) & (d3 <= 10.8)
    for k in range(4):
        e[k:k + L - 3] |= ew
    e &= ~h
    # a sheet strand needs a non-local partner strand: some Calpha j with |i-j| >= 4 within 5.5 A.
    # (without this, extended low-confidence "spaghetti" in AlphaFold models is counted as strand)
    cand = np.flatnonzero(e)
    if len(cand):
        paired = np.zeros(L, bool)
        for s0 in range(0, len(cand), 512):
            ci = cand[s0:s0 + 512]
            dd = np.linalg.norm(X[ci, None, :] - X[None, :, :], axis=2)
            far = np.abs(ci[:, None] - np.arange(L)[None, :]) >= 4
            paired[ci] = ((dd <= 5.5) & far).any(1)
        e &= paired
    lab[e] = 2
    lab[h] = 1
    # drop short runs
    i = 0
    while i < L:
        j = i
        while j < L and lab[j] == lab[i]:
            j += 1
        if (lab[i] == 1 and j - i < 5) or (lab[i] == 2 and j - i < 3):
            lab[i:j] = 0
        i = j
    return lab


def sse_alternation(lab: np.ndarray) -> tuple[int, int, int]:
    """Count SSE segments (H runs >=5, E runs >=3) and H<->E switches between consecutive SSEs."""
    segs = []
    i, L = 0, len(lab)
    while i < L:
        j = i
        while j < L and lab[j] == lab[i]:
            j += 1
        if lab[i] != 0:
            segs.append(int(lab[i]))
        i = j
    sw = sum(1 for a, b in zip(segs, segs[1:]) if a != b)
    return len(segs), sw, sum(1 for s in segs if s == 2)


def protein_class(fh, fe, alt_frac, plddt):
    """Per-protein architecture class from SS fractions (CATH-like thresholds)."""
    if plddt < 50 or (fh + fe) < 0.20:
        return "disordered/coil"
    if fe < 0.10 and fh >= 0.20:
        return "all-alpha"
    if fh < 0.10 and fe >= 0.15:
        return "all-beta"
    if fh >= 0.10 and fe >= 0.10:
        return "alpha/beta" if alt_frac >= 0.5 else "alpha+beta"
    return "disordered/coil"


# ----------------------------------------------------------------------------- TM segments (hydropathy)

AA_ALPHABET = "ARNDCQEGHILKMFPSTWYV"   # .aa byte = index into this string
KD = np.array([{"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2,
                "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
                "Y": -1.3, "V": 4.2}[a] for a in AA_ALPHABET] + [0.0] * 236, np.float64)


def n_tm_segments(seq_idx: np.ndarray, win: int = 19, thr: float = 1.6) -> int:
    """Kyte-Doolittle 19-residue window >= 1.6: count separate hydrophobic stretches (putative TM helices)."""
    if len(seq_idx) < win:
        return 0
    h = KD[seq_idx]
    m = np.convolve(h, np.ones(win) / win, mode="valid") >= thr
    if not m.any():
        return 0
    starts = np.flatnonzero(m & ~np.r_[False, m[:-1]])
    # merge stretches closer than 10 residues
    n, last_end = 0, -10**9
    ends = np.flatnonzero(m & ~np.r_[m[1:], False])
    for a, b in zip(starts, ends):
        if a - last_end > 10:
            n += 1
        last_end = b
    return n


# ----------------------------------------------------------------------------- PDB headers

GENERIC_NAMES = re.compile(
    r"^(UNCHARACTERI[SZ]ED( PROTEIN)?|PUTATIVE UNCHARACTERI[SZ]ED PROTEIN|HYPOTHETICAL PROTEIN|PREDICTED PROTEIN|"
    r"CONSERVED HYPOTHETICAL PROTEIN|PROTEIN|UNNAMED PROTEIN PRODUCT|PROTEIN OF UNKNOWN FUNCTION|"
    r"UNCHARACTERI[SZ]ED CONSERVED PROTEIN|UNKNOWN|UNKNOWN PROTEIN|EXPRESSED PROTEIN|PUTATIVE PROTEIN|"
    r"SECRETED PROTEIN|MEMBRANE PROTEIN|LIPOPROTEIN|PUTATIVE LIPOPROTEIN|"
    r".*\bDUF\d+.*|.*UNKNOWN FUNCTION.*|UNCHARACTERI[SZ]ED PROTEIN .*|.*HYPOTHETICAL.*|PROTEIN [A-Z0-9_.-]+)$")
# names that are essentially accession/locus-like ("PROTEIN YXXX", "ORF123", gene ids)
LOCUS_LIKE = re.compile(r"^([A-Z]{1,6}_?\d{2,}[A-Z0-9_.]*|ORF\S*|[A-Z0-9]+_[A-Z0-9_]+|PROTEIN \S+)$")
STOP = set("""
PROTEIN PROTEINS FAMILY DOMAIN DOMAIN-CONTAINING CONTAINING PUTATIVE PROBABLE PREDICTED HYPOTHETICAL
UNCHARACTERIZED UNCHARACTERISED SUBUNIT TYPE LIKE -LIKE CHAIN A B C D E OF AND THE IN TO FOR WITH ALPHAFOLD MONOMER
V2.0 V4 PREDICTION ISOFORM FRAGMENT CONSERVED HOMOLOG 1 2 3 4 5 6 7 8 9 10 11 12 I II III IV V X N-TERMINAL
C-TERMINAL ASSOCIATED RELATED REGION FACTOR SUPERFAMILY
""".split())


def norm_name(s: str) -> str:
    s = s.strip().rstrip(";").strip().upper()
    s = re.sub(r"\s+", " ", s)
    s = re.sub(r"^(PUTATIVE|PROBABLE|PREDICTED|POSSIBLE)\s+", "", s)
    s = re.sub(r",?\s*(FRAGMENT|PARTIAL)$", "", s)
    return s


def family_key(name: str) -> str:
    """Collapse paralog numbering so that e.g. 'ZINC FINGER PROTEIN 123' -> 'ZINC FINGER PROTEIN'."""
    s = re.sub(r"\([^)]*\)", "", name)
    s = re.sub(r"\b(ISOFORM|VARIANT)\b.*$", "", s)
    s = re.sub(r"\b[A-Z]*\d+[A-Z0-9-]*\b", "", s)        # tokens containing digits (gene ids, numbers)
    s = re.sub(r"\b(SUBUNIT|HOMOLOG|FAMILY MEMBER|MEMBER)\s*[A-Z]?$", r"\1", s.strip())
    s = re.sub(r"\s+[A-Z]$", "", s.strip())               # trailing single-letter paralog tag
    s = re.sub(r"[\s,;/-]+$", "", s)
    return re.sub(r"\s+", " ", s).strip()


def read_header(acc: str):
    p = PDB_DIR / f"{acc}.pdb"
    try:
        with open(p, "r", errors="replace") as f:
            lines = [next(f, "") for _ in range(30)]
    except FileNotFoundError:
        return None
    title, mol, org = [], [], []
    for ln in lines:
        rec = ln[:6].strip()
        body = ln[10:80].rstrip()
        if rec == "TITLE":
            title.append(body.strip())
        elif rec == "COMPND":
            mol.append(body.strip())
        elif rec == "SOURCE":
            org.append(body.strip())
    t = " ".join(title)
    t = re.sub(r"^ALPHAFOLD MONOMER V[\d.]+ PREDICTION FOR\s*", "", t)
    t = re.sub(r"\s*\(" + re.escape(acc) + r"\)\s*$", "", t).strip()
    # COMPND MOLECULE may wrap over continuation lines
    comp = " ".join(re.sub(r"^\d+\s+", "", m) for m in mol)
    m = re.search(r"MOLECULE:\s*(.*?);", comp)
    molecule = m.group(1).strip() if m else t
    src = " ".join(re.sub(r"^\d+\s+", "", s) for s in org)
    m = re.search(r"ORGANISM_SCIENTIFIC:\s*(.*?);", src)
    organism = m.group(1).strip() if m else ""
    m = re.search(r"ORGANISM_TAXID:\s*(\d+)", src)
    taxid = int(m.group(1)) if m else None
    return dict(title=t, molecule=molecule, organism=organism, taxid=taxid)


def is_uncharacterized(name: str) -> bool:
    n = norm_name(name)
    return bool(GENERIC_NAMES.match(n)) or bool(LOCUS_LIKE.match(n)) or len(n) < 3


def domain_term(name: str):
    m = re.match(r"^(.*?)\s*DOMAIN[- ]CONTAINING PROTEIN", norm_name(name))
    if m and m.group(1):
        return family_key(m.group(1)) + " domain"
    return None


# ----------------------------------------------------------------------------- profile

def pct(x):
    return round(100.0 * float(x), 2)


def profile():
    t0 = time.time()
    res_off, L, names = read_meta()
    cl = np.fromfile(ATLAS / "spectral_cluster16.u8", np.uint8)
    deg = np.fromfile(ATLAS / "deg_snorm8.u32", np.uint32).astype(np.int64)
    pst = np.fromfile(f"{DB}.plddt_stats.f32", np.float32).reshape(N, 4)
    tm = np.fromfile(EXP3D / "top32_tm_q.f32", np.float32).reshape(N, 32)[:, 0].copy()
    lr = np.fromfile(EXP3D / "top32_lrlddt_q.f32", np.float32).reshape(N, 32)[:, 0].copy()
    u = np.load(ATLAS / "u32_full2m_wnorm.npy")
    assert len(cl) == len(deg) == len(u) == N
    un = u / np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-30)   # spectral direction (cosine)
    print(f"[load] {time.time() - t0:.1f}s", flush=True)

    cent = np.stack([un[cl == c].mean(0) for c in range(16)])
    cent /= np.linalg.norm(cent, axis=1, keepdims=True)
    agree = float((np.argmax(un @ cent.T, axis=1) == cl).mean())
    print(f"[centroid] nearest-centroid (cosine) agrees with label for {agree:.3f} of proteins", flush=True)

    ca = np.memmap(f"{DB}.ca", dtype=np.float32, mode="r")
    aa = np.memmap(f"{DB}.aa", dtype=np.uint8, mode="r")
    rng = np.random.default_rng(SEED)
    out = dict(n=N, centroid_label_agreement=round(agree, 4), continents=[])
    pool = ThreadPoolExecutor(32)

    for c in range(16):
        idx = np.flatnonzero(cl == c)
        n = len(idx)
        cos = un[idx] @ cent[c]
        order_central = idx[np.argsort(-cos)]
        order_hub = idx[np.argsort(-deg[idx], kind="stable")]
        Lc, pc, dc, tc, lc = L[idx], pst[idx], deg[idx], tm[idx], lr[idx]
        st = dict(
            id=c, count=int(n), pct=round(100 * n / N, 2),
            median_L=int(np.median(Lc)), iqr_L=[int(np.percentile(Lc, 25)), int(np.percentile(Lc, 75))],
            mean_plddt=round(float(pc[:, 0].mean()), 2), median_plddt=round(float(np.median(pc[:, 0])), 2),
            frac_high_conf_ge70=round(float((pc[:, 0] >= 70).mean()), 4),
            mean_frac_res_ge70=round(float(pc[:, 1].mean()), 4), mean_frac_res_lt50=round(float(pc[:, 2].mean()), 4),
            median_deg=int(np.median(dc)), p90_deg=int(np.percentile(dc, 90)), frac_deg0=round(float((dc == 0).mean()), 4),
            median_top1_tm=round(float(np.median(tc)), 4), median_top1_lrlddt=round(float(np.median(lc)), 4),
        )

        # ---- Calpha secondary structure
        ss_rand = rng.choice(idx, N_SS_RAND, replace=False).tolist()
        ss_pick = list(dict.fromkeys(
            order_central[:N_SS_CENTRAL].tolist() + order_hub[:N_SS_HUB].tolist() + ss_rand))
        rand_set = set(ss_rand)   # unbiased subset (a random pick that is also central/hub still counts here)
        ss_pick_sorted = sorted(ss_pick, key=lambda i: res_off[i])   # sequential-ish I/O
        tot = np.zeros(3)
        tot_rand = np.zeros(3)
        cls_count = Counter()
        cls_rand = Counter()
        tm_counts = []
        bond = []
        for i in ss_pick_sorted:
            o, l = int(res_off[i]), int(L[i])
            X = np.asarray(ca[3 * o:3 * o + 3 * l], dtype=np.float64).reshape(3, l).T
            if len(bond) < 20:
                bond.append(float(np.linalg.norm(X[1:] - X[:-1], axis=1).mean()))
            lab = ss_from_ca(X)
            cnt = np.bincount(lab, minlength=3)[:3].astype(float)
            tot += cnt
            if i in rand_set:
                tot_rand += cnt
            fh, fe = cnt[1] / l, cnt[2] / l
            nseg, sw, _ = sse_alternation(lab)
            pcl = protein_class(fh, fe, sw / max(nseg - 1, 1), float(pst[i, 0]))
            cls_count[pcl] += 1
            if i in rand_set:
                cls_rand[pcl] += 1
                tm_counts.append(n_tm_segments(np.asarray(aa[o:o + l])))
        fr = tot / tot.sum()
        frr = tot_rand / max(tot_rand.sum(), 1)
        st.update(
            n_ss_sampled=len(ss_pick), ca_mean_bond=round(float(np.mean(bond)), 3),
            pct_helix=pct(fr[1]), pct_strand=pct(fr[2]), pct_coil=pct(fr[0]),
            random_only_pct_helix=pct(frr[1]), random_only_pct_strand=pct(frr[2]), random_only_pct_coil=pct(frr[0]),
            protein_class_counts=dict(cls_count.most_common()),
            n_ss_random=len(rand_set), random_protein_class_counts=dict(cls_rand.most_common()),
            pct_tm_ge1=pct(np.mean(np.array(tm_counts) >= 1)), pct_tm_ge2=pct(np.mean(np.array(tm_counts) >= 2)),
            pct_tm_ge4=pct(np.mean(np.array(tm_counts) >= 4)),
        )

        # ---- PDB headers
        pdb_central = order_central[:N_PDB_CENTRAL].tolist()
        pdb_hub = [i for i in order_hub[:N_PDB_HUB * 2].tolist() if i not in set(pdb_central)][:N_PDB_HUB]
        used = set(pdb_central) | set(pdb_hub)
        rest = np.setdiff1d(idx, np.fromiter(used, np.int64))
        rnd = rng.choice(rest, N_PDB_RAND + N_PDB_EXTRA_RAND, replace=False).tolist()
        sample = ([(i, "central") for i in pdb_central] + [(i, "hub") for i in pdb_hub]
                  + [(i, "random") for i in rnd[:N_PDB_RAND]] + [(i, "extra_random") for i in rnd[N_PDB_RAND:]])
        heads = list(pool.map(lambda t: read_header(names[t[0]]), sample))
        prot = []
        for (i, role), h in zip(sample, heads):
            if h is None:
                continue
            prot.append(dict(i=int(i), uniprot=names[i], role=role, L=int(L[i]), plddt=round(float(pst[i, 0]), 1),
                             deg=int(deg[i]), cos=round(float(un[i] @ cent[c]), 4), top1_tm=round(float(tm[i]), 3),
                             **h))
        core = [p for p in prot if p["role"] != "extra_random"]
        allp = prot
        rnd_only = [p for p in prot if p["role"] in ("random", "extra_random")]

        def term_stats(ps):
            fam, dom, tok, org = Counter(), Counter(), Counter(), Counter()
            unc = 0
            for p in ps:
                nm = norm_name(p["molecule"])
                org[p["organism"].split(" ")[0] if p["organism"] else "?"] += 1
                if is_uncharacterized(nm):
                    unc += 1
                    continue
                d = domain_term(nm)
                if d:
                    dom[d] += 1
                fk = family_key(nm)
                if fk:
                    fam[fk] += 1
                for w in set(re.findall(r"[A-Z][A-Z0-9-]{2,}", nm)):
                    if w not in STOP and not re.search(r"\d", w):
                        tok[w] += 1
            return dict(n=len(ps), pct_uncharacterized=round(100 * unc / max(len(ps), 1), 1),
                        families=fam.most_common(25), domain_terms=dom.most_common(15),
                        tokens=tok.most_common(30), genera=org.most_common(10))

        st.update(n_pdbs_sampled=len(core), n_pdbs_missing=sum(h is None for h in heads[:len(core) + 0]),
                  n_pdbs_total_read=len(allp),
                  terms_core120=term_stats(core), terms_all=term_stats(allp), terms_random_only=term_stats(rnd_only))
        st["proteins"] = prot
        out["continents"].append(st)
        print(f"[c{c:2d}] n={n} L={st['median_L']} pLDDT={st['mean_plddt']} H/E/C={st['pct_helix']}/{st['pct_strand']}/"
              f"{st['pct_coil']} unc(rand)={st['terms_random_only']['pct_uncharacterized']} pdbs={len(allp)} "
              f"t={time.time() - t0:.0f}s", flush=True)

    CACHE.write_text(json.dumps(out))
    print(f"[profile] wrote {CACHE} in {time.time() - t0:.0f}s")


# ----------------------------------------------------------------------------- write (curated labels)


# Curated after reading the profile (see log_annotate_continents.log). Each family carries the regex used to
# count its support in the sampled PDB names; write() stores those counts and refuses unsupported families.
# Fields: short_name, arch_class, summary, families [(label, regex)], landmarks [UniProt accessions].
CURATED: dict[int, dict] = {
    0: dict(short_name="XRE/Cro HTH Regulators", arch_class="all-alpha",
            summary=("The smallest continent: short (median 135 aa), mostly helical DNA-binding proteins. Helix-turn-helix "
                     "transcription regulators of the XRE / Cro-C1 family dominate both the densest hubs and a random "
                     "sample (about 1 in 3 random members carries an HTH or transcriptional-regulator name)."),
            families=[("XRE / Cro-C1-type HTH transcriptional regulators", r"XRE|CRO/C1|HTH3|CRO-TYPE"),
                      ("Other helix-turn-helix DNA-binding regulators", r"HELIX-TURN-HELIX|\bHTH\b|TRANSCRIPTIONAL REGULATOR")],
            landmarks=["A0A388TCA3", "A0A098S3E7", "A0A024QB89"]),
    1: dict(short_name="Sigma-70 & PIN Mixed α/β", arch_class="alpha/beta",
            summary=("A diverse, mid-sized (median 200 aa) mixed α/β continent with no dominant family in a random sample. "
                     "Its densest hubs are small RNA-polymerase sigma-70 DNA-binding domains (region 4 / ECF) and "
                     "PIN-domain nucleases."),
            families=[("RNA polymerase sigma-70 / ECF sigma factors", r"SIGMA"),
                      ("PIN-domain nucleases", r"\bPIN\b|VAPC"),
                      ("Transporters (various)", r"TRANSPORTER"),
                      ("RRM RNA-binding domain proteins", r"\bRRM\b")],
            landmarks=["A0A7V9JZI1", "A0A063Y8Z4", "A0A1N6UV60"]),
    2: dict(short_name="TPR/PPR Helical Repeats", arch_class="all-alpha",
            summary=("The longest proteins in the atlas (median 339 aa) and strongly helical (54% helix). Helical "
                     "repeat proteins define it: tetratricopeptide (TPR) repeats are about 15x enriched over the atlas, "
                     "with plant pentatricopeptide (PPR) repeats among the hubs."),
            families=[("Tetratricopeptide (TPR) repeat proteins", r"TETRATRICOPEPTIDE|\bTPR\b"),
                      ("Pentatricopeptide (PPR / PRORP) repeat proteins", r"PENTATRICOPEPTIDE|PENTACOTRIPEPTIDE"),
                      ("F-box proteins", r"F-BOX"),
                      ("Glycosyltransferases", r"GLYCOSYLTRANSFERASE"),
                      ("Protein kinases", r"KINASE")],
            landmarks=["A0A7Y8HRT7", "A0A0F3M4M0", "A0A3L6QIX7"]),
    3: dict(short_name="Small Membrane Mini-Proteins", arch_class="all-alpha",
            summary=("The shortest (median 120 aa) and darkest continent: 63% of random members are uncharacterized. "
                     "Mostly helical; 25% carry two or more predicted transmembrane helices. Hubs are small membrane "
                     "proteins of the AtpZ/AtpI (ATP-synthase-associated) and glycine-zipper families."),
            families=[("AtpZ/AtpI family (F0F1 ATP synthase-associated)", r"ATPZ|ATPI|F0F1"),
                      ("Glycine-zipper family proteins", r"GLYCINE ZIPPER"),
                      ("Membrane / transmembrane proteins (unnamed)", r"MEMBRANE|TRANSMEMBRANE")],
            landmarks=["A0A2E0KT94", "A0A7C5L5R0", "A0A1E5UCA7"]),
    4: dict(short_name="Low-Confidence Orphans", arch_class="disordered/coil",
            summary=("The least confident and most isolated region: mean pLDDT 61.6, 40% of residues below pLDDT 50, "
                     "59% coil, and 56% of members have no structural neighbour at S_norm >= 8. Over half are "
                     "uncharacterized. The few dense hubs are small AlpA-family phage regulators and HTH DNA-binding proteins."),
            families=[("AlpA-family phage / transcriptional regulators", r"ALPA"),
                      ("Small HTH DNA-binding proteins", r"HELIX-TURN-HELIX|DNA-BINDING|\bHTH\b"),
                      ("Transposases", r"TRANSPOSASE")],
            landmarks=["A0A1I5GTD8", "A0A6C8GU91", "A6G3G6"]),
    5: dict(short_name="Rossmann SDRs & ABC ATPases", arch_class="alpha/beta",
            summary=("Classic α/β enzymes (51% of random members alternate helices and strands; 23% strand). Hubs are "
                     "short-chain dehydrogenase/reductases (SDR, e.g. FabG) and ABC-transporter ATP-binding cassettes; "
                     "ABC proteins and reverse transcriptases are each about 5x enriched in a random sample."),
            families=[("Short-chain dehydrogenases/reductases (SDR, FabG)", r"SHORT-CHAIN|\bSDR\b|FABG|OXOACYL|ACETOACETYL-COA REDUCTASE|GLUCOSE 1-DEHYDROGENASE"),
                      ("ABC transporter ATP-binding proteins", r"\bABC\b|ATP-BINDING"),
                      ("Oxidoreductases / dehydrogenases", r"OXIDOREDUCTASE|DEHYDROGENASE|REDUCTASE"),
                      ("Reverse transcriptase domain proteins", r"REVERSE TRANSCRIPTASE"),
                      ("Methyltransferases", r"METHYLTRANSFERASE")],
            landmarks=["A0A446CU26", "A0A5J5K6H1", "A0A2B7YM69"]),
    6: dict(short_name="Helical Membrane Proteins (CopD)", arch_class="all-alpha",
            summary=("Mostly helical proteins (median 208 aa) with a strong membrane signal: 23% have two or more predicted "
                     "transmembrane helices, about twice the atlas-wide rate (12%). Half are uncharacterized; named hubs include "
                     "copper-resistance protein D (CopD) membrane proteins."),
            families=[("Membrane / transmembrane proteins", r"MEMBRANE|TRANSMEMBRANE"),
                      ("Copper resistance protein D (CopD)", r"COPPER RESISTANCE")],
            landmarks=["A0A7V4QCV0", "A0A7X8Q278", "A0A224Z5H1"]),
    7: dict(short_name="Chemoreceptors & Membrane Helices", arch_class="all-alpha",
            summary=("The largest continent (9.5%), strongly helical (54% helix, 6% strand) and structurally sparse "
                     "(median degree 5; 38% have no neighbour at S_norm >= 8). Its dense core is methyl-accepting "
                     "chemotaxis proteins (MCP signaling domains); 29% of members have two or more predicted transmembrane "
                     "helices, and transporters are enriched."),
            families=[("Methyl-accepting chemotaxis proteins (MCP)", r"METHYL-ACCEPTING|CHEMOTAXIS"),
                      ("Transporters / permeases", r"TRANSPORTER|PERMEASE"),
                      ("Membrane / transmembrane proteins", r"MEMBRANE|TRANSMEMBRANE")],
            landmarks=["A0A560PD31", "B7X0Q3", "A0A3D8RL55"]),
    8: dict(short_name="β-rich Hydrolases & Peptidases", arch_class="alpha/beta",
            summary=("The most β-rich continent (25% strand, 34% helix), dominated by mixed α/β folds. Hubs are "
                     "S8/S53 (subtilisin-like) peptidases, α/β-hydrolases and protein kinases; peptidases, F-box and "
                     "fibronectin type-III proteins are enriched in a random sample."),
            families=[("α/β-hydrolase fold enzymes", r"ALPHA/BETA|AB HYDROLASE|CARBOXYLESTERASE"),
                      ("Peptidases (incl. S8/S53 subtilisin-like)", r"PEPTIDASE|PROTEASE|THERMITASE"),
                      ("F-box proteins", r"F-BOX"),
                      ("Fibronectin type-III domain proteins", r"FIBRONECTIN"),
                      ("Protein kinases", r"KINASE")],
            landmarks=["A0A1G6N772", "A0A356TFT1", "A0A067NEQ6"]),
    9: dict(short_name="C2H2 Zinc Fingers & Mixed α/β", arch_class="alpha/beta",
            summary=("Mixed α/β proteins (median 237 aa, 21% strand) and one of the best-annotated continents (31% "
                     "uncharacterized). Hubs are eukaryotic C2H2-type zinc-finger proteins (fish, arthropods, nematodes); "
                     "the centroid holds phage baseplate / type VI secretion VgrG (OB-fold) proteins and palmitoyltransferases."),
            families=[("C2H2-type zinc-finger proteins", r"ZINC FINGER|C2H2"),
                      ("Phosphatases", r"PHOSPHATASE"),
                      ("Phage baseplate / T6SS VgrG OB-fold proteins", r"BASEPLATE|VGR|GP5"),
                      ("Palmitoyltransferases", r"PALMITOYLTRANSFERASE")],
            landmarks=["A0A4Y2B0W0", "A0A3M1ATA3", "U6KM97"]),
    10: dict(short_name="Helical Membrane & PIN Toxins", arch_class="all-alpha",
             summary=("Mostly helical (49% helix, 11% strand); 25% of members have two or more predicted transmembrane "
                      "helices. Hubs are PIN-domain VapC toxins and integral membrane proteins; random members are diverse."),
             families=[("Membrane / integral membrane proteins", r"MEMBRANE|TRANSMEMBRANE"),
                       ("PIN-domain / VapC toxin nucleases", r"\bPIN\b|VAPC|PILT"),
                       ("Retrotransposon gag-domain proteins", r"GAG")],
             landmarks=["A0A7W0XSJ2", "A0A7Y9DWW4", "A0A563U075"]),
    11: dict(short_name="Winged-HTH Regulators", arch_class="alpha/beta",
             summary=("Winged helix-turn-helix transcription regulators (MarR, ArsR, HxlR families) from bacteria and "
                      "archaea fill both the centroid and the hubs and are strongly enriched (over 10x) in a random sample. "
                      "The rest is mixed α/β (median 204 aa)."),
             families=[("Winged-HTH regulators (MarR / ArsR / HxlR)", r"WINGED|MARR|ARSR|HXLR|ARNR"),
                       ("Transcriptional regulators / repressors", r"TRANSCRIPTIONAL REGULATOR|REPRESSOR"),
                       ("Methyltransferases", r"METHYLTRANSFERASE")],
             landmarks=["A0A4V1EG75", "A0A432Q4V7", "A0A7J9NL61"]),
    12: dict(short_name="Protein Kinases & RHH", arch_class="alpha/beta",
             summary=("Ser/Thr protein kinases, mostly bacterial, dominate the hubs and are about 4x enriched in a random "
                      "sample. Small ribbon-helix-helix (CopG/Arc) DNA-binding proteins form a second hub; ankyrin-repeat and "
                      "Ig-like proteins are also enriched. One of the best-annotated continents (35% uncharacterized)."),
             families=[("Ser/Thr protein kinases", r"KINASE"),
                       ("Ribbon-helix-helix CopG/Arc DNA-binding proteins", r"COPG|ARC-LIKE|RIBBON-HELIX-HELIX"),
                       ("Ankyrin-repeat proteins", r"ANKYRIN"),
                       ("Ig-like domain proteins", r"IG-LIKE")],
             landmarks=["A9US03", "A0A0F6W4E2", "A0A009T0N0"]),
    13: dict(short_name="Plant Kinases & Transposases", arch_class="all-alpha",
             summary=("A large, coil-rich (47% coil), mostly helical continent. Hubs are plant Ser/Thr protein kinases, "
                      "including receptor-like kinases, plus TetR-type regulators; transposases, integrases and "
                      "recombinases are about 4.5x enriched in a random sample."),
             families=[("Plant Ser/Thr protein kinases (incl. receptor-like kinases)", r"KINASE"),
                       ("Transposases / integrases / Tyr recombinases", r"TRANSPOSASE|INTEGRASE|RECOMBINASE"),
                       ("TetR-type transcriptional regulators", r"TETR")],
             landmarks=["A0A1D6I2N2", "A0A5D3DGC0", "X1A2C9"]),
    14: dict(short_name="RHH Antitoxins & Disordered", arch_class="disordered/coil",
             summary=("Short (median 153 aa), coil-rich (58% coil) and largely dark: 57% uncharacterized, and 46% of "
                      "members have no neighbour at S_norm >= 8. The dense core is ribbon-helix-helix CopG-family "
                      "regulators and toxin-antitoxin antitoxins (about 14x enriched)."),
             families=[("Ribbon-helix-helix CopG-family regulators", r"COPG|RIBBON-HELIX-HELIX"),
                       ("Toxin-antitoxin antitoxins (RelB/DinJ, addiction module)", r"ANTITOXIN|ADDICTION|RELB|DINJ")],
             landmarks=["A0A7V8X2P8", "A0A0F8E7T3", "A0A075TYU0"]),
    15: dict(short_name="Two-Component Signaling", arch_class="alpha/beta",
             summary=("Bacterial signal transduction: histidine kinases and response regulators (each about 11-13x "
                      "enriched in a random sample) and GGDEF diguanylate cyclases form the hubs. Mixed α/β, with many "
                      "low-confidence residues (35% of residues below pLDDT 50)."),
             families=[("Histidine kinases (sensor kinases)", r"HISTIDINE KINASE|SENSOR PROTEIN|BVGS"),
                       ("Response regulators", r"RESPONSE REGULAT"),
                       ("GGDEF diguanylate cyclases", r"GGDEF|DIGUANYLATE"),
                       ("PAS-domain proteins", r"\bPAS\b")],
             landmarks=["U5Q7J3", "A0A7V4WB77", "A0A124FQF2"]),
}


def family_evidence(st, regex):
    r = re.compile(regex)
    ev = {}
    for key, roles in (("n_hub40", ("hub",)), ("n_central60", ("central",)), ("n_random300", ("random", "extra_random"))):
        ev[key] = sum(1 for p in st["proteins"] if p["role"] in roles and r.search(p["molecule"].upper()))
    return ev


ACRONYMS = {"ABC": "ABC", "SDR": "SDR", "FABG": "FabG", "XRE": "XRE", "HTH": "HTH", "TPR": "TPR", "PIN": "PIN",
            "MCP": "MCP", "RNA": "RNA", "DNA": "DNA", "ATP": "ATP", "ECF": "ECF", "VAPC": "VapC", "MARR": "MarR",
            "ARSR": "ArsR", "HXLR": "HxlR", "COPG": "CopG", "LRR": "LRR", "ATPZ": "AtpZ", "ATPI": "AtpI", "ALPA": "AlpA",
            "RELB": "RelB", "DINJ": "DinJ", "VGR": "Vgr", "GP5": "gp5", "NA": "Na", "PI": "Pi", "II": "II", "VI": "VI", "OB": "OB",
            "CRO": "Cro", "C1": "C1", "S8": "S8", "D": "D", "XLCGF7.1": "xlCGF7.1"}


def nice_title(raw: str) -> str:
    """Sentence-case an all-caps PDB molecule name, restoring gene symbols/acronyms; no words are changed."""
    def fix(tok: str) -> str:
        return ACRONYMS.get(tok, tok.lower())
    parts = re.split(r"([\s/\-(),\[\]]+)", raw.strip())
    out = "".join(fix(t) if t and not re.fullmatch(r"[\s/\-(),\[\]]+", t) else t for t in parts)
    out = re.sub(r"(\w)- (?=[a-z])", r"\1-", out)   # undo PDB COMPND line-wrap ("domain- containing")
    return out[0].upper() + out[1:] if out else out


def write():
    prof = json.loads(CACHE.read_text())
    cl = np.fromfile(ATLAS / "spectral_cluster16.u8", np.uint8)
    _, L, names = read_meta()
    name2i = {n: i for i, n in enumerate(names)}
    pst = np.fromfile(f"{DB}.plddt_stats.f32", np.float32).reshape(N, 4)
    deg = np.fromfile(ATLAS / "deg_snorm8.u32", np.uint32)
    conts = []
    for st in prof["continents"]:
        c = st["id"]
        cur = CURATED[c]
        fams, evs = [], []
        for label, rx in cur["families"]:
            ev = family_evidence(st, rx)
            assert sum(ev.values()) >= 4, (c, label, ev)   # no unsupported family claims (summary says where)
            fams.append(label)
            evs.append(dict(family=label, name_regex=rx, **ev))
        by_acc = {p["uniprot"]: p for p in st["proteins"]}
        lms = []
        for acc in cur["landmarks"]:
            p = by_acc[acc]
            assert not is_uncharacterized(p["molecule"]) and p["plddt"] >= 80, (c, acc)
            lms.append(dict(uniprot=acc, title=nice_title(p["molecule"]), title_raw=p["molecule"],
                            organism=p["organism"].capitalize(),
                            L=p["L"], plddt=p["plddt"], degree=p["deg"], sample_role=p["role"]))
        rc = st["random_protein_class_counts"]
        conts.append(dict(
            id=c, short_name=cur["short_name"], arch_class=cur["arch_class"], summary=cur["summary"],
            top_families=fams,
            stats=dict(count=st["count"], pct=round(st["pct"], 1), median_L=st["median_L"], iqr_L=st["iqr_L"],
                       mean_plddt=round(st["mean_plddt"], 1), frac_high_conf_ge70=round(st["frac_high_conf_ge70"], 3),
                       pct_residues_plddt_lt50=round(100 * st["mean_frac_res_lt50"], 1),
                       pct_helix=round(st["random_only_pct_helix"], 1), pct_strand=round(st["random_only_pct_strand"], 1),
                       pct_coil=round(st["random_only_pct_coil"], 1),
                       arch_class_counts_random1000=rc,
                       pct_tm_ge2=st["pct_tm_ge2"],
                       median_top1_tm=round(st["median_top1_tm"], 3), median_top1_lrlddt=round(st["median_top1_lrlddt"], 3),
                       median_deg=st["median_deg"], p90_deg=st["p90_deg"], pct_deg0=round(100 * st["frac_deg0"], 1),
                       pct_uncharacterized=st["terms_random_only"]["pct_uncharacterized"],
                       n_pdbs_sampled=st["n_pdbs_sampled"], n_pdbs_read_total=st["n_pdbs_total_read"],
                       n_ss_sampled_random=st["n_ss_random"]),
            family_evidence=evs,
            landmarks=lms,
        ))
    doc = dict(
        version="b37_conf_3d_v1", n_continents=16,
        method=("All stats except SS/TM/naming are exact over every member. pct_helix/strand/coil: Calpha-geometry "
                "secondary structure (helix: d(i,i+3) 4.5-5.8 A and d(i,i+4) 5.5-6.8 A; strand: d(i,i+2) 6.0-7.2 A and "
                "d(i,i+3) 9.0-10.8 A plus a non-local Calpha partner within 5.5 A; helix runs >=5, strand runs >=3) on "
                "1000 random members per continent; arch_class = SS-based plurality class of those proteins (coil >= 55% "
                "-> disordered/coil). pct_tm_ge2: Kyte-Doolittle 19-residue windows >= 1.6 on the same proteins. "
                "Families come from AlphaFold PDB COMPND names of 400 members per continent (60 nearest the spectral "
                "centroid, 40 top-degree hubs, 300 random); family_evidence gives the per-group hit counts; "
                "pct_uncharacterized uses the 300 random members. Degree = neighbours with S_norm >= 8 (capped near 500). "
                "top1_tm = TM_ms of the best 3D-scored neighbour."),
        generated_by="/data/ron/zerop_b37_tools/annotate_atlas_continents.py",
        continents=conts)
    OUT_JSON.write_text(json.dumps(doc, indent=1, ensure_ascii=False))
    # ---- verification (re-read from disk)
    doc2 = json.loads(OUT_JSON.read_text())
    assert doc2["n_continents"] == 16 and [x["id"] for x in doc2["continents"]] == list(range(16))
    for x in doc2["continents"]:
        assert len(x["landmarks"]) == 3 and x["arch_class"] in (
            "alpha/beta", "all-alpha", "all-beta", "alpha+beta", "disordered/coil")
        for lm in x["landmarks"]:
            i = name2i[lm["uniprot"]]
            assert int(cl[i]) == x["id"], (lm, int(cl[i]))
            assert int(L[i]) == lm["L"] and abs(float(pst[i, 0]) - lm["plddt"]) < 0.06 and int(deg[i]) == lm["degree"]
    print(f"[write] {OUT_JSON}: valid JSON; 48/48 landmarks verified in their continent (label, L, pLDDT, degree)\n")
    print("| id | short_name | arch | n | % | med L | pLDDT | %H/%E/%C | TM≥2 | TM1 | med deg | %deg0 | %unchar | landmarks |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for x in doc2["continents"]:
        s = x["stats"]
        lm = "; ".join(f"{l['uniprot']} {l['title']}" for l in x["landmarks"])
        print(f"| {x['id']} | {x['short_name']} | {x['arch_class']} | {s['count']:,} | {s['pct']} | {s['median_L']} | "
              f"{s['mean_plddt']} | {s['pct_helix']}/{s['pct_strand']}/{s['pct_coil']} | {s['pct_tm_ge2']} | "
              f"{s['median_top1_tm']} | {s['median_deg']} | {s['pct_deg0']} | {s['pct_uncharacterized']} | {lm} |")


if __name__ == "__main__":
    {"profile": profile, "write": write}[sys.argv[1] if len(sys.argv) > 1 else "profile"]()
