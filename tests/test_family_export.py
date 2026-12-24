"""End-to-end and unit tests for per-family phylogeny export bundles."""
from __future__ import annotations

import csv
import io
import json
import math
import re
import sys
import zipfile
from collections import OrderedDict
from pathlib import Path
from threading import BoundedSemaphore, Lock
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
import zstandard as zstd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import phylo_store as P  # noqa: E402
import server as S  # noqa: E402
from test_atlas import test_client as atlas_test_client  # noqa: E402


NO_BRANCH_SUPPORTS = {"joint_ml": None, "struct_ml": None, "struct_dist": None}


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


@pytest.mark.parametrize(("newick", "counts"), [
    (
        "[&U](('A,);[leaf]':0.1,'O''Brien':0.2)[node (]0.0000:0.3,"
        "(C,D,E)'0.9520'[outer [nested] comment]:0.4,(F,G)1.0000:0.5,H)0.1000[root]:0.0;",
        (3, 3),
    ),
    ("((A,B):0.1,(C,D)[0.9]:0.2,(E,F)NaN,(G,H)'',(I,J)1e999,(K,L)inf,(M,N)clade)0.8;", (0, 7)),
    ("(A:0.2,B:0.2,C:0.2)0.9520;", (0, 0)),
    ("((A,B)0.8,(C,D));", (1, 1)),
    ("((A,B),(C,D)[x]0.8);", (1, 1)),
    ("((A,B)0.8,(C,D)0.80);", (1, 1)),
    ("((A,B)0.8,(C,D)0.9);", (0, 1)),
    ("((A,B)0.8,(C,D)NaN);", (0, 1)),
    ("((A,B),(C,D));", (0, 1)),
    ("(A,((B,C)0.8,D));", (1, 1)),
    (None, (0, 0)),
])
def test_inspect_newick_supports(newick, counts):
    assert P._inspect_newick_supports(newick) == counts


@pytest.fixture
def synthetic_core(tmp_path):
    def build(n_members, **blob):
        fid = "123"
        blob["member_ids"] = np.arange(n_members)
        profile = P._Profile(
            index=0, n_members=n_members, width=1, n_human=0, dark_frac=1.0, mean_cc=0.0,
            tier="unannotated_other", counts={"Bacteria": n_members}, rep="",
            pfam=None, pgap=None, annotation_name=None, search_text="",
        )
        store = object.__new__(P.PhyloStore)
        store._sto = P._StockholmArchive(tmp_path)
        store._events = {"invisible_sites": {}, "core_loss": {}}
        store._catalog = {fid: profile}
        store._atlas = SimpleNamespace(
            family_payload=lambda _: blob, protein_flags=np.zeros(n_members, dtype=np.uint8)
        )
        store._member_brief = lambda dom_id, *_: {"uniprot": f"P{dom_id + 1}", "dom_id": dom_id}
        store._attached_members = lambda *_: (0, [])
        store._logo = lambda _: None
        family = store.get_family(fid, SimpleNamespace(cached_meta=lambda _: {}))
        _, payload = store._build_core_export(fid, family, blob, profile)
        files = _read_zip(payload)
        meta = json.loads(files["metadata.json"])
        readme = files["README.txt"].decode("utf-8")
        assert family["has_branch_supports"] is meta["has_branch_supports"]
        assert family["branch_supports"] == meta["branch_supports"]
        assert family["tree_builders"] == meta["tree_builders"]
        assert set(family["trees"]) == {"default_tree", *NO_BRANCH_SUPPORTS}
        for key in meta["trees_included"]:
            assert files[f"trees/{key}.nwk"].decode().strip() == family["trees"][key]
        assert f"  - {meta['branch_support_note']}" in readme
        return meta, readme

    return build


def test_core_export_with_sh_alrt_supports(synthetic_core):
    meta, readme = synthetic_core(
        4,
        newick_0p_ml="((P1:0.1,P2:0.1)0.0000:0.2,P3:0.1,P4:0.1);",
        newick_joint_ml="((P1:0.1,P3:0.1)0.9520:0.2,P2:0.1,P4:0.1);",
        newick_0p_tree="((P1:0.1,P2:0.1):0.2,P3:0.1,P4:0.1);",
        branch_stats={"sh_alrt": {
            "method": "SH-aLRT", "newick_scale": "fraction", "reps": 1000, "block": 10, "circular": True,
            "trees": {"struct_ml": {}, "joint_ml": {}},
        }},
    )
    expected = {
        "method": "SH-aLRT", "newick_scale": "fraction", "reps": 1000, "block": 10, "circular": True,
        "n_supported": 1, "n_internal": 1,
    }
    assert meta["has_branch_supports"] is True
    assert meta["branch_supports"] == {"struct_ml": expected, "joint_ml": expected, "struct_dist": None}
    assert "SH-aLRT branch supports are included in joint_ml, struct_ml" in readme
    assert "fraction scale (0.0000–1.0000). Multiply by 100 for %" in readme
    assert "1,000 circular block replicates, block length 10" in readme
    assert "struct_dist carries branch lengths only" in readme


@pytest.mark.parametrize("mixed", [False, True], ids=["dist-only", "mixed"])
def test_core_export_with_tbe_supports(synthetic_core, mixed):
    meta, readme = synthetic_core(
        4,
        newick_0p_tree="((P1:0.1,P2:0.1)0.8400:0.2,P3:0.1,P4:0.1);",
        newick_0p_ml="((P1:0.1,P3:0.1)92:0.2,P2:0.1,P4:0.1);" if mixed else None,
        branch_stats={
            "sh_alrt": {"newick_scale": "percent", "reps": 1000, "block": 5,
                        "circular": False, "trees": {"struct_ml": {}}},
            "distance_bootstrap": {
                "method": "TBE", "reps": 100, "block": 20,
                "circular": True, "builder": "BME+NNI", "seed": 17,
                "trees": {"struct_dist": {"method": "TBE", "newick_scale": "fraction", "block": 10}},
            },
        },
    )
    assert meta["has_branch_supports"] is True
    assert meta["tree_builders"] == {"struct_dist": "bme"}
    assert meta["branch_supports"]["struct_dist"] == {
        "method": "TBE", "newick_scale": "fraction", "reps": 100, "block": 10, "circular": True,
        "builder": "BME+NNI", "seed": 17, "n_supported": 1, "n_internal": 1,
    }
    assert "TBE branch supports are included in struct_dist" in readme
    assert "100 circular block replicates, block length 10" in readme
    assert "Tree builder used for replicates was BME+NNI" in readme
    if mixed:
        assert meta["branch_supports"]["struct_ml"]["method"] == "SH-aLRT"
        assert "SH-aLRT branch supports are included in struct_ml" in readme
        assert "percent scale (0–100)" in readme
        assert "1,000 block replicates, block length 5" in readme
    else:
        assert meta["branch_supports"]["struct_ml"] is None
        assert "SH-aLRT" not in readme


def test_three_member_core_export_has_no_splits_to_test(synthetic_core):
    meta, readme = synthetic_core(
        3,
        newick_0p_ml="(P1:0.1,P2:0.1,P3:0.1)1.0000;",
        branch_stats={"sh_alrt": {"trees": {"struct_ml": {}}}},
    )
    assert meta["has_branch_supports"] is False
    assert meta["branch_supports"] == NO_BRANCH_SUPPORTS
    assert "fewer than 4 members have no nontrivial internal unrooted splits to test" in readme


def test_v1_core_export_reports_branch_lengths_only(synthetic_core):
    meta, readme = synthetic_core(
        4,
        newick_0p_ml="((P1:0.1,P2:0.1):0.2,P3:0.1,P4:0.1);",
        newick_joint_ml="((P1:0.1,P3:0.1):0.2,P2:0.1,P4:0.1);",
        branch_stats={"model": "bm_polynull"},
    )
    assert meta["has_branch_supports"] is False
    assert meta["branch_supports"] == NO_BRANCH_SUPPORTS
    assert "Newick trees for this family carry branch lengths only" in readme


def test_branch_support_summary_rejects_partial_and_unvalidated_labels():
    trees = {
        "struct_ml": "((A,B)0.9520,(C,D):0.1,E);",
        "joint_ml": "((A,C)0.9520,B,D,E);",
        "struct_dist": "((A,B)1.0000,C,D,E);",
    }
    branch_stats = {"sh_alrt": {"trees": {"struct_ml": {}}}}
    assert P._branch_support_summary(trees, branch_stats) == (False, NO_BRANCH_SUPPORTS)


@pytest.mark.parametrize(("scale", "label"), [
    ("fraction", "1.2500"), ("fraction", "-0.1000"), ("fraction", ""),
    ("fraction", "1e999"), ("percent", "100.001"),
])
def test_distance_supports_reject_out_of_range_and_partial_labels(scale, label):
    trees = {"struct_dist": f"((A,B)0.8400:0.1,(C,D){label}:0.1,E);"}
    stats = {"distance_bootstrap": {"method": "TBE", "newick_scale": scale, "trees": {"struct_dist": {}}}}
    assert P._branch_support_summary(trees, stats) == (False, NO_BRANCH_SUPPORTS)


@pytest.mark.parametrize(("group", "tree_key"), [("distance_bootstrap", "struct_dist"), ("sh_alrt", "joint_ml")])
@pytest.mark.parametrize("override", [
    {"method": "SH-aLRT"}, {"newick_scale": "percent"}, {"reps": 0}, {"block": -1},
    {"circular": "yes"}, {"reps": True}, {"block": 10.0}, {"newick_scale": []},
])
def test_branch_support_summary_rejects_invalid_overrides(group, tree_key, override):
    trees = {tree_key: "((A,B)0.84:0.1,C,D);"}
    stats = {group: {
        "method": "TBE", "newick_scale": "fraction", "reps": 100, "block": 10,
        "circular": True, "trees": {tree_key: override},
    }}
    assert P._branch_support_summary(trees, stats) == (False, NO_BRANCH_SUPPORTS)


@pytest.mark.parametrize("newick", [
    "((A,B)[x]1.25:0,C,D);",
    "((A,B)[x]0.84:0,(C,D));",
])
def test_core_support_checks_comment_labels_and_unrooted_root(newick):
    trees = {"struct_dist": newick}
    stats = {"distance_bootstrap": {"trees": {"struct_dist": {}}}}
    assert P._branch_support_summary(trees, stats) == (False, NO_BRANCH_SUPPORTS)


@pytest.mark.parametrize(("stats", "builder"), [
    ({"builder": "bionj", "distance_bootstrap": {"builder": "BME+NNI"}}, "bionj"),
    ({"distance_bootstrap": {"builder": "NJ"}}, "nj"),
    ({}, "bme"),
])
def test_core_export_distance_builder(synthetic_core, stats, builder):
    meta, _ = synthetic_core(4, newick_0p_tree="((P1,P2),P3,P4);", branch_stats=stats)
    assert meta["tree_builders"] == {"struct_dist": builder}


def test_neighborhood_export_has_no_branch_supports():
    store = object.__new__(P.PhyloStore)
    state = SimpleNamespace(base=SimpleNamespace(lookup=lambda _: 1))
    newick = "((P1:0.1,P2:0.1):0.2,P3:0.1,P4:0.1);"
    trees = {"joint_ml": None, "struct_ml": None, "struct_dist": newick, "default_tree": "struct_dist"}
    live = {"source": "neighborhood_3d", "query_uniprot": "P1", "trees": trees, "builder": "nj",
            "has_branch_supports": False, "branch_supports": NO_BRANCH_SUPPORTS}
    with patch.object(store, "build_neighborhood_phylo", side_effect=lambda *args, **kwargs: live.copy()):
        family = store.get_family("nb:P1", state)
        _, payload = store.build_family_export("nb:P1", state)
    assert family["trees"] == trees
    assert family["has_branch_supports"] is False
    assert family["branch_supports"] == NO_BRANCH_SUPPORTS
    meta = json.loads(_read_zip(payload)["metadata.json"])
    assert family["builder"] == meta["builder"] == "nj"
    assert meta["has_branch_supports"] is False
    assert "branch lengths only" in meta["branch_support_note"]


def test_deep_region_supports_and_export(monkeypatch):
    monkeypatch.setitem(sys.modules, "bmel", None)
    names = ["Q", "A", "B", "C", "D", "E"]
    width = 140
    query = np.tile(np.array([1.0, 0.0], dtype=np.float32), (width, 1))
    alignments = []
    for angle, start, end in [(0.15, 0, 80), (1.1, 0, 60), (1.25, 0, 60), (0.3, 80, 140), (0.4, 80, 140)]:
        mapping = np.full(width, -1, dtype=np.int32)
        mapping[start:end] = np.arange(end - start)
        target = np.tile(np.array([math.cos(angle), math.sin(angle)], dtype=np.float32), (end - start, 1))
        if end == 80:
            target[60:] = [math.cos(0.4), math.sin(0.4)]
        alignments.append(SimpleNamespace(mapping=mapping, target=target, blocks=[{"q_start": start + 1, "q_end": end}]))

    store = object.__new__(P.PhyloStore)
    store._deep_lock = store._neighborhood_lock = Lock()
    store._alignment_slots = BoundedSemaphore(1)
    store._deep_cache = OrderedDict()
    store._deep_inflight = {}
    store._open_residues = lambda _: None
    store._compute_deep_phylo = lambda *_: {
        "source": "deep_3d", "family_id": "deep:Q", "query_uniprot": "Q", "n_members": len(names),
        "domain_trees": P._deep_domain_trees(query, alignments, names),
    }
    state = SimpleNamespace(base=SimpleNamespace(N=len(names), lookup=lambda _: 0))
    family = store.get_family("deep:Q", state)
    assert family["has_branch_supports"] is True
    region, short = family["domain_trees"]
    assert region["q_span"] == [1, 60] and region["members"] == names[:4]
    assert short["q_span"] == [81, 140] and short["members"] == ["Q", "D", "E"]
    assert region["builder"] == short["builder"] == "nj"
    assert short["branch_supports"] is None
    assert region["branch_supports"] == {
        "method": "Block bootstrap", "newick_scale": "fraction", "reps": 100, "block": 10, "circular": True,
        "n_supported": 1, "n_internal": 1, "builder": "NJ", "column_grid": "query",
    }
    # Both children of the midpoint root represent the same unrooted quartet split.
    assert P._inspect_newick_supports(region["newick"], 1.0) == (1, 1)
    assert re.findall(r"\)([\d.]+):", region["newick"]) == ["1.0000"]
    assert P._inspect_newick_supports(short["newick"])[0] == 0

    # The query–A distance includes its extra 20 columns outside the displayed span.
    features = [query, *(a.target for a in alignments[:3])]
    reference = np.zeros((4, 4))
    for i in range(4):
        for j in range(i):
            overlap = min(len(features[i]), len(features[j]))
            cosines = np.sum(features[i][:overlap] * features[j][:overlap], axis=1)
            reference[i, j] = reference[j, i] = -math.log(float(cosines.mean()))
    newick, _ = P._neighbor_joining(reference, names[:4])
    assert re.sub(r"\)\d\.\d{4}:", "):", region["newick"]) == newick

    filename, payload = store.build_family_export("deep:Q", state)
    assert filename == "0p-atlas-domains-Q.zip"
    store._deep_cache.clear()
    assert store.build_deep_phylo(0, state) == family
    assert store.build_family_export("deep:Q", state) == (filename, payload)
    files = _read_zip(payload)
    meta = json.loads(files["metadata.json"])
    assert meta["has_branch_supports"] is True
    assert meta["domain_trees"] == [{k: v for k, v in tree.items() if k != "newick"} for tree in (region, short)]
    readme = files["README.txt"].decode()
    assert meta["branch_support_note"] in readme
    assert "Block bootstrap branch supports are included in trees/region_dom_1.nwk" in readme
    assert "100 circular block replicates, block length 10" in readme
    assert "full query grid with one shared block draw" in readme
    assert "trees/region_dom_2.nwk carries branch lengths only" in readme
    for tree in (region, short):
        assert files[f"trees/region_{tree['id']}.nwk"].decode().strip() == tree["newick"]


def test_deep_bootstrap_leaves_tree_unchanged_when_valid_draws_run_out():
    newick = "((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);"
    valid = np.zeros((6, 60), dtype=bool)
    valid[np.arange(6), np.arange(6) * 10] = True
    with patch.object(P, "_neighbor_joining") as build:
        result = P._deep_tree_support(newick, list("ABCD"), build, "NJ", valid * 0.9, valid, seed=0)
    assert result == (newick, None)
    build.assert_not_called()


def test_deep_bootstrap_distances_match_direct_resampling():
    reference = "((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);"
    alternative = "((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);"
    width, seed = 23, 23
    valid = np.ones((6, width), dtype=bool)
    valid[0, 4:] = False
    cosines = np.linspace(0.04, 0.98, 6 * width).reshape(6, width)
    cosines[~valid] = 0
    rng = np.random.default_rng(seed)
    expected = []
    first_valid = 0
    rows, cols = np.tril_indices(4, k=-1)
    for draw in range(125):
        starts = rng.integers(0, width, size=3)
        columns = np.concatenate([np.arange(start, start + 10) for start in starts])[:width] % width
        if not valid[:, columns].any(axis=1).all():
            continue
        first_valid += draw < 100
        expected.append([-math.log(np.clip(pair[columns[mask[columns]]].mean(), 0.05, 1.0))
                         for pair, mask in zip(cosines, valid, strict=True)])
    assert first_valid < 100 <= len(expected)

    observed = []

    def build(matrix, members):
        assert members == list("ABCD")
        observed.append(matrix[rows, cols])
        return (reference if len(observed) <= 78 else alternative), []

    annotated, support = P._deep_tree_support(reference, list("ABCD"), build, "NJ", cosines, valid, seed)
    np.testing.assert_allclose(observed, expected[:100], rtol=1e-14)
    assert re.findall(r"\)([\d.]+):", annotated) == ["0.7800"]
    assert support["n_supported"] == support["n_internal"] == 1


@pytest.fixture(scope="module")
def client():
    if not (S.PHYLO_DIR / "atlas_export" / "family_index.json").is_file() or not S.META.is_file():
        pytest.skip("AFDB-2M or phylogeny dataset unavailable")
    attrs = ("BASE", "STATE", "META_IDX", "CA", "SHARD3D", "INCOMING_DOMAIN", "PHYLO")
    saved = {name: getattr(S, name) for name in attrs}
    try:
        with atlas_test_client(S.app) as c:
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
    assert set(meta["trees_included"]) == {"joint_ml", "struct_ml", "struct_dist"}
    assert meta["branch_stats"]["model"] == "bm_polynull"
    sh_trees = (meta["branch_stats"].get("sh_alrt") or {}).get("trees") or {}
    supported_trees = set()
    for key in meta["trees_included"]:
        n_supported, n_internal = P._inspect_newick_supports(files[f"trees/{key}.nwk"].decode("utf-8"))
        if sh_trees.get(key) is not None and n_internal > 0 and n_supported == n_internal:
            supported_trees.add(key)
    assert meta["has_branch_supports"] is fam_json["has_branch_supports"] is bool(supported_trees)
    assert meta["branch_supports"] == fam_json["branch_supports"]
    assert {key for key, support in meta["branch_supports"].items() if support is not None} == supported_trees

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
    assert fam_nb["has_branch_supports"] is False
    assert fam_nb["branch_supports"] == NO_BRANCH_SUPPORTS
    assert fam_nb["builder"] in ("bme", "nj")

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
    nb_meta = json.loads(f_nb["metadata.json"])
    assert nb_meta["track_step"] == 1
    assert nb_meta["has_branch_supports"] is False
    assert nb_meta["builder"] == fam_nb["builder"]

    # U2UMQ6 (AsCas12a) is >1,200 aa too: deep export MUST keep all query columns
    fam_deep = client.get("/api/phylo/family/deep:U2UMQ6").json()
    assert fam_deep["has_branch_supports"] is True
    assert fam_deep["branch_supports"] == NO_BRANCH_SUPPORTS
    r_deep = client.get("/api/phylo/family/deep:U2UMQ6/export")
    assert r_deep.status_code == 200
    assert r_deep.headers["content-disposition"] == 'attachment; filename="0p-atlas-domains-U2UMQ6.zip"'
    f_deep = _read_zip(r_deep.content)
    assert {"README.txt", "metadata.json", "alignment.fasta", "columns.tsv", "members.tsv"} <= set(f_deep)
    assert any(name.startswith("trees/region_") and name.endswith(".nwk") for name in f_deep)
    recs_deep = _parse_fasta(f_deep["alignment.fasta"].decode("utf-8"))
    _, deep_cols = _parse_tsv(f_deep["columns.tsv"])
    assert len(deep_cols) == len(recs_deep[0][1])
    deep_meta = json.loads(f_deep["metadata.json"])
    assert deep_meta["track_step"] == 1
    assert deep_meta["has_branch_supports"] is True
    for tree, region in zip(fam_deep["domain_trees"], deep_meta["domain_trees"], strict=True):
        assert region["builder"] == tree["builder"] in ("bme", "nj")
        assert region["branch_supports"] == tree["branch_supports"]
        if support := tree["branch_supports"]:
            assert P._inspect_newick_supports(tree["newick"], 1.0) == (support["n_supported"], support["n_internal"])
        assert f_deep[f"trees/region_{tree['id']}.nwk"].decode().strip() == tree["newick"]


def test_unknown_family_export_returns_404(client):
    assert client.get("/api/phylo/family/not-a-real-family/export").status_code == 404
