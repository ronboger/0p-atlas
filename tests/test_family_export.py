"""End-to-end and unit tests for per-family phylogeny export bundles."""
from __future__ import annotations

import csv
import io
import json
import sys
import zipfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
import zstandard as zstd
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import phylo_store as P  # noqa: E402
import server as S  # noqa: E402


def _read_zip(payload: bytes) -> dict[str, bytes]:
    with zipfile.ZipFile(io.BytesIO(payload), "r") as zf:
        return {name: zf.read(name) for name in zf.namelist()}


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = None
    chunks: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:].strip()
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def _parse_tsv(data: bytes) -> tuple[list[str], list[dict[str, str]]]:
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))
    header = io.StringIO(data.decode("utf-8")).readline().rstrip("\n").split("\t")
    return header, rows


def test_stockholm_archive_reads_plain_multiframe_zst_wrapped_and_tier_isolation(tmp_path):
    rec1 = (
        "# STOCKHOLM 1.0\n"
        "#=GF ID AFDB3D_FAM_42\n"
        "#=GF AC AFDB3D_42\n"
        "P11111 ACDE\n"
        "P22222 ACDE\n"
        "\n"
        "P11111 -FG\n"
        "P22222 F-G\n"
        "#=GC RF xxxxx.x\n"
        "#=GC Cc_cons 9988709\n"
        "//\n"
    ).encode("utf-8")
    # Second record intentionally omits trailing newline after //
    rec2 = (
        "# STOCKHOLM 1.0\n"
        "#=GF ID AFDB3D_FAM_99\n"
        "Q11111 MKL\n"
        "Q22222 MRL\n"
        "//"
    ).encode("utf-8")

    # Plain .sto
    plain_dir = tmp_path / "plain"
    plain_dir.mkdir()
    (plain_dir / "afdb_3d_novel.sto").write_bytes(rec1 + rec2)
    arch_plain = P._StockholmArchive(plain_dir)
    try:
        assert arch_plain.has_tier("strict_novel")
        assert not arch_plain.has_tier("bridge")
        assert not arch_plain.has_tier("known")
        assert not arch_plain.has_tier("unannotated_other")

        # Known / unannotated_other must not trigger archive loading
        assert arch_plain.get("42", "known") == (None, None)
        assert arch_plain.get("42", "unannotated_other") == (None, None)
        assert arch_plain._loaded == {}

        sto, src = arch_plain.get("42", "strict_novel")
        assert src == "afdb_3d_novel.sto"
        assert sto is not None and "#=GF ID AFDB3D_FAM_42" in sto and sto.rstrip().endswith("//")
        fasta = P._stockholm_to_fasta(sto, {"P11111": {"title": "Test protein", "organism": "E. coli", "plddt": 88.4}})
        recs = _parse_fasta(fasta)
        assert len(recs) == 2
        assert recs[0][0].startswith("P11111 Test protein [E. coli] pLDDT=88.4")
        assert recs[0][1] == "ACDE-FG"
        assert recs[1][1] == "ACDEF-G"

        sto99, _ = arch_plain.get("99", "strict_novel")
        assert sto99 is not None and "Q22222 MRL" in sto99
        assert arch_plain.get("missing", "strict_novel") == (None, None)
    finally:
        arch_plain.close()
    # Closed archive must not reopen or raise EBADF
    assert arch_plain.get("42", "strict_novel") == (None, None)

    # Multi-frame .sto.zst (concatenated independent frames)
    zst_dir = tmp_path / "zst"
    zst_dir.mkdir()
    cctx = zstd.ZstdCompressor()
    (zst_dir / "afdb_3d_bridge.sto.zst").write_bytes(cctx.compress(rec1) + cctx.compress(rec2))
    arch_zst = P._StockholmArchive(zst_dir)
    try:
        assert arch_zst.has_tier("bridge")
        assert not arch_zst.has_tier("strict_novel")
        sto1, src1 = arch_zst.get("42", "bridge")
        sto2, src2 = arch_zst.get("99", "bridge")
        assert src1 == src2 == "afdb_3d_bridge.sto.zst"
        assert sto1 is not None and "#=GC Cc_cons 9988709" in sto1
        assert sto2 is not None and "Q22222 MRL" in sto2
    finally:
        arch_zst.close()


def test_missing_core_tracks_emit_blank_cells_not_zeros():
    store = object.__new__(P.PhyloStore)
    store._sto = P._StockholmArchive(Path("/nonexistent"))
    store._events = {"invisible_sites": {}, "core_loss": {}}
    profile = P._Profile(
        index=0, n_members=2, width=3, n_human=0, dark_frac=1.0, mean_cc=0.0,
        tier="unannotated_other", counts={"Bacteria": 2}, rep="P1",
        pfam=None, pgap=None, annotation_name=None, search_text="",
    )
    family = {
        "family_id": "123", "display_name": "Test Family", "n_members": 2, "n_attached": 0,
        "novelty_tier": "unannotated_other", "superkingdom_counts": {"Bacteria": 2},
        "n_human": 0, "dark_frac": 1.0, "pfam39": None, "pgap13": None, "badges": [],
        "discovery_notes": [], "trees": {"joint_ml": None, "struct_ml": None, "struct_dist": "(P1:0.1,P2:0.1);", "default_tree": "struct_dist"},
        "members": [
            {"uniprot": "P1", "dom_id": 1, "tree_label": "P1", "L": 100, "plddt": 85.0,
             "loo_anomaly": float("nan"), "is_outlier": False, "superkingdom_name": "Bacteria",
             "organism": "E. coli", "title": "Hypothetical", "is_human": False},
        ],
        "logo": None, "attached_members": [],
    }
    blob = {"branch_stats": {"r": float("nan")}, "discovery": {}}
    _, payload = store._build_core_export("123", family, blob, profile, all_attached=[])
    files = _read_zip(payload)
    _, col_rows = _parse_tsv(files["columns.tsv"])
    assert len(col_rows) == 3
    for row in col_rows:
        assert row["cc"] == "" and row["occ"] == "" and row["mean_conf_norm"] == "" and row["mean_clipped_plddt"] == ""
    readme = files["README.txt"].decode("utf-8")
    assert "tier 'unannotated_other'" in readme
    assert "annotated 'known'" not in readme
    meta = json.loads(files["metadata.json"])
    assert meta["branch_stats"]["r"] is None


@pytest.fixture(scope="module")
def client():
    if not (S.PHYLO_DIR / "atlas_export" / "family_index.json").is_file() or not S.META.is_file():
        pytest.skip("AFDB-2M or phylogeny dataset unavailable")
    attrs = ("BASE", "STATE", "META_IDX", "CA", "SHARD3D", "INCOMING_DOMAIN", "PHYLO")
    saved = {name: getattr(S, name) for name in attrs}
    try:
        with TestClient(S.app) as c:
            if S.PHYLO is None:
                pytest.skip("Phylogeny store unavailable")
            yield c
    finally:
        if S.PHYLO is not None and S.PHYLO is not saved["PHYLO"]:
            S.PHYLO.close()
        if S.INCOMING_DOMAIN is not None and S.INCOMING_DOMAIN is not saved["INCOMING_DOMAIN"]:
            S.INCOMING_DOMAIN.close()
        for name, val in saved.items():
            setattr(S, name, val)


def test_dark_family_export_bundle_complete(client):
    fam_json = client.get("/api/phylo/family/288").json()
    assert fam_json["novelty_tier"] == "strict_novel"
    assert fam_json["has_alignment_export"] is True

    r = client.get("/api/phylo/family/288/export", headers={"Accept-Encoding": "gzip"})
    assert r.status_code == 200
    assert r.headers["content-type"] == "application/zip"
    assert r.headers["content-disposition"] == 'attachment; filename="0p-atlas-family-288.zip"'
    assert "content-encoding" not in r.headers
    assert "etag" in r.headers
    assert "public" in r.headers.get("cache-control", "")

    # Deterministic bytes + 304 on matching ETag
    r_304 = client.get("/api/phylo/family/288/export", headers={"If-None-Match": r.headers["etag"]})
    assert r_304.status_code == 304
    r2 = client.get("/api/phylo/family/288/export")
    assert r2.content == r.content

    files = _read_zip(r.content)
    expected = {
        "README.txt",
        "metadata.json",
        "trees/joint_ml.nwk",
        "trees/struct_ml.nwk",
        "trees/struct_dist.nwk",
        "alignment.sto",
        "alignment.fasta",
        "profile_consensus.fasta",
        "columns.tsv",
        "members.tsv",
    }
    assert expected <= set(files)

    meta = json.loads(files["metadata.json"].decode("utf-8"))
    assert meta["export_schema"] == "0p_atlas_family_export_v1"
    assert meta["family_id"] == "288"
    assert meta["novelty_tier"] == "strict_novel"
    assert meta["n_members"] == 49
    assert meta["msa_width"] == 89
    assert meta["alignment_included"] is True
    assert meta["has_branch_supports"] is False
    assert set(meta["trees_included"]) == {"joint_ml", "struct_ml", "struct_dist"}
    assert meta["branch_stats"]["model"] == "bm_polynull"

    sto = files["alignment.sto"].decode("utf-8")
    assert sto.startswith("# STOCKHOLM 1.0")
    assert "#=GC RF" in sto and "#=GC Cc_cons" in sto

    fasta_recs = _parse_fasta(files["alignment.fasta"].decode("utf-8"))
    assert len(fasta_recs) == 49
    assert {len(seq) for _, seq in fasta_recs} == {89}

    col_hdr, col_rows = _parse_tsv(files["columns.tsv"])
    assert col_hdr == [
        "col", "cc", "occ", "aa_entropy_nats", "aa_entropy_bits",
        "mean_conf_norm", "mean_clipped_plddt", "is_invisible_site", "is_core_loss_col",
    ]
    assert len(col_rows) == 89
    assert col_rows[0]["col"] == "1" and col_rows[-1]["col"] == "89"

    mem_hdr, mem_rows = _parse_tsv(files["members.tsv"])
    assert "plddt" in mem_hdr and "loo_anomaly" in mem_hdr
    assert len(mem_rows) == 49
    assert all(row["uniprot"] for row in mem_rows)

    for tree_name in ("trees/joint_ml.nwk", "trees/struct_ml.nwk", "trees/struct_dist.nwk"):
        nwk = files[tree_name].decode("utf-8").strip()
        assert nwk.startswith("(") and nwk.endswith(";")


def test_bridge_known_and_full_attached_exports(client):
    bridge_fid = next(fid for fid, p in S.PHYLO._catalog.items() if p.tier == "bridge")
    known_fid = next(fid for fid, p in S.PHYLO._catalog.items() if p.tier == "known")

    r_bridge = client.get(f"/api/phylo/family/{bridge_fid}/export")
    assert r_bridge.status_code == 200
    f_bridge = _read_zip(r_bridge.content)
    assert "alignment.sto" in f_bridge and "alignment.fasta" in f_bridge
    assert json.loads(f_bridge["metadata.json"])["alignment_included"] is True

    r_known = client.get(f"/api/phylo/family/{known_fid}/export")
    assert r_known.status_code == 200
    f_known = _read_zip(r_known.content)
    assert "alignment.sto" not in f_known
    assert "columns.tsv" in f_known and "members.tsv" in f_known
    assert json.loads(f_known["metadata.json"])["alignment_included"] is False

    # Verify families with >50 attached members export ALL of them (not truncated to 50)
    heavy_fid = next((fid for fid, slots in S.PHYLO._attached_by_fam.items() if len(slots) > 60), None)
    if heavy_fid is not None:
        r_heavy = client.get(f"/api/phylo/family/{heavy_fid}/export")
        assert r_heavy.status_code == 200
        f_heavy = _read_zip(r_heavy.content)
        meta_heavy = json.loads(f_heavy["metadata.json"])
        _, att_rows = _parse_tsv(f_heavy["attached_members.tsv"])
        assert meta_heavy["n_attached"] > 50
        assert len(att_rows) == meta_heavy["n_attached"]


def test_live_homolog_and_deep_exports_full_resolution(client):
    # Q99ZW2 is 1,368 aa (>1,200 browser downsample threshold): export MUST keep all 1,368 columns
    fam_nb = client.get("/api/phylo/family/nb:Q99ZW2").json()
    assert "_full_tracks" not in fam_nb
    assert fam_nb["msa_tracks"]["step"] == 2

    r_nb = client.get("/api/phylo/family/nb:Q99ZW2/export")
    assert r_nb.status_code == 200
    assert r_nb.headers["content-disposition"] == 'attachment; filename="0p-atlas-homologs-Q99ZW2.zip"'
    f_nb = _read_zip(r_nb.content)
    assert {"README.txt", "metadata.json", "trees/struct_dist.nwk", "alignment.fasta", "columns.tsv", "members.tsv"} <= set(f_nb)
    recs_nb = _parse_fasta(f_nb["alignment.fasta"].decode("utf-8"))
    assert len(recs_nb) >= 2 and recs_nb[0][0].startswith("Q99ZW2")
    msa_width = len(recs_nb[0][1])
    assert msa_width > 1200
    _, nb_cols = _parse_tsv(f_nb["columns.tsv"])
    assert len(nb_cols) == msa_width
    assert nb_cols[0]["col"] == "1" and nb_cols[-1]["col"] == str(msa_width)
    assert json.loads(f_nb["metadata.json"])["track_step"] == 1

    # U2UMQ6 (AsCas12a) is >1,200 aa too: deep export MUST keep all query columns
    r_deep = client.get("/api/phylo/family/deep:U2UMQ6/export")
    assert r_deep.status_code == 200
    assert r_deep.headers["content-disposition"] == 'attachment; filename="0p-atlas-domains-U2UMQ6.zip"'
    f_deep = _read_zip(r_deep.content)
    assert {"README.txt", "metadata.json", "alignment.fasta", "columns.tsv", "members.tsv"} <= set(f_deep)
    assert any(name.startswith("trees/region_") and name.endswith(".nwk") for name in f_deep)
    recs_deep = _parse_fasta(f_deep["alignment.fasta"].decode("utf-8"))
    _, deep_cols = _parse_tsv(f_deep["columns.tsv"])
    assert len(deep_cols) == len(recs_deep[0][1])
    assert json.loads(f_deep["metadata.json"])["track_step"] == 1


def test_unknown_family_export_returns_404(client):
    assert client.get("/api/phylo/family/not-a-real-family/export").status_code == 404
