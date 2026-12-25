"""Exercise compact neighbor browsing without loading the production atlas."""

import os
import sqlite3
import struct
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import server
from test_seo_analytics import make_client

N_PROTEINS = 43
MAX_STORED = 40
FULL_COUNT = 200
FULL_PROFILE = [(973 - 8 * i) / 1000 for i in range(64)]
SHORT_PROFILE = [0.941, 0.834, 0.592, 0.485, 0.121]
BROWSE_FILE = "neighbor_browse.bin"
LEGACY_BROWSE_FILES = (
    "neighbor_browse.json", "neighbor_browse.offsets.u64",
    "neighbor_browse.summary.bin", "neighbor_browse.edges.bin",
)
HEADER = struct.Struct("<8sQQQQQQQ")
OFFSETS_OFF = 64
SUMMARY_OFF = OFFSETS_OFF + (N_PROTEINS + 1) * 8
EDGES_OFF = SUMMARY_OFF + N_PROTEINS * 136
PROTEIN_URL = "/api/protein/QUERY"


@pytest.fixture
def browse_dir(tmp_path):
    stored_edges = MAX_STORED + 5
    offsets = [0, 0, MAX_STORED, stored_edges] + [stored_edges] * (N_PROTEINS - 3)
    summary = struct.Struct("<II64H")
    empty = bytes(summary.size)
    payload = (
        HEADER.pack(b"0PNB01\0\0", N_PROTEINS, MAX_STORED, FULL_COUNT + 5, stored_edges,
                    OFFSETS_OFF, SUMMARY_OFF, EDGES_OFF)
        + struct.pack(f"<{len(offsets)}Q", *offsets)
        + empty + summary.pack(FULL_COUNT, 155, *(973 - 8 * i for i in range(64)))
        + summary.pack(5, 3, 941, 834, 592, 485, 121, *([999] * 59))
        + empty * (N_PROTEINS - 3)
        + b"".join(
            struct.pack("<IfHHHH", tid, 24.0 + tid / 4, 8764, 6546, 4321, 57)
            for tid in [*range(3, N_PROTEINS), *range(3, 8)]
        )
    )
    (tmp_path / BROWSE_FILE).write_bytes(payload)
    return tmp_path


@pytest.fixture
def browse_store(browse_dir):
    store = server.CompactNeighborBrowseStore(browse_dir, expected_n=N_PROTEINS)
    try:
        yield store
    finally:
        store.close()


@pytest.fixture
def browse_base():
    return SimpleNamespace(
        N=N_PROTEINS, L=[64, 100, 100] + [64] * (N_PROTEINS - 3), resolve=lambda query: 1,
        q={key: [0, 2, 0] for key in ("q_max", "q_r10", "q_r100", "q_r1000", "q_r10k", "q_min")},
    )


@pytest.fixture
def browse_state():
    return SimpleNamespace(
        top_t=[(1,) if tid % 2 else () for tid in range(N_PROTEINS)],
        neighbours=lambda i: ([{"dom_id": tid, "tm_q": 0.876} for tid in range(3, 35)], "top32"),
        cached_meta=lambda ids: {},
        brief=lambda i, entry: {"uniprot": "QUERY" if i == 1 else f"HIT{i}", "dom_id": i},
        bridge_score=lambda i: None,
        sources={"top32": "top32 fixture", "deg_snorm8": None},
        plddt_stats=None, version=1, sigs={}, plddt=True, clusters=[], roles_p=None, roles_sig=None,
        continent_net=None, continents=[], continent_annotations=None, summary={"length": {}},
        content_sig="neighbor browse fixture", kingdom_sig=None, meta=None,
    )


@pytest.fixture
def client(monkeypatch, tmp_path, browse_base, browse_state):
    for name, value in {
        "BASE": browse_base, "STATE": browse_state, "SHARD3D": None, "NEIGHBOR_BROWSE": None,
        "PHYLO": None, "CA": None, "META_IDX": None, "INCOMING_DOMAIN": None, "PDB_DIR": tmp_path,
        "MAX_NEIGHBORS_BROWSE": 100, "_json_cache": server._CachedJsonResponse(),
    }.items():
        monkeypatch.setattr(server, name, value)
    # Entering the app lifespan would load the production dataset.
    test_client = make_client(server.app)
    try:
        yield test_client
    finally:
        test_client.close()


@pytest.mark.parametrize("field,value,message", [
    (0, b"unknown", "magic"),
    (1, N_PROTEINS + 1, "protein count"),
    (2, MAX_STORED - 1, "query edge count exceeds max_k"),
    (3, MAX_STORED, "stored edge count"),
    (5, OFFSETS_OFF - 1, "section offsets"),
    (6, SUMMARY_OFF + 1, "section offsets"),
    (7, EDGES_OFF - 1, "section offsets"),
])
def test_rejects_invalid_header(browse_dir, field, value, message):
    path = browse_dir / BROWSE_FILE
    payload = bytearray(path.read_bytes())
    header = list(HEADER.unpack_from(payload))
    header[field] = value
    HEADER.pack_into(payload, 0, *header)
    path.write_bytes(payload)
    with pytest.raises(ValueError, match=message):
        server.CompactNeighborBrowseStore(browse_dir, expected_n=N_PROTEINS)


@pytest.mark.parametrize("size,message", [
    (OFFSETS_OFF - 1, "truncated.*header"),
    (SUMMARY_OFF - 1, "file size"),
    (EDGES_OFF - 1, "file size"),
    (-1, "file size"),
])
def test_rejects_truncated_file(browse_dir, size, message):
    path = browse_dir / BROWSE_FILE
    path.write_bytes(path.read_bytes()[:size])
    with pytest.raises(ValueError, match=message):
        server.CompactNeighborBrowseStore(browse_dir)


@pytest.mark.parametrize("index,bad_offset", [(0, 1), (3, MAX_STORED - 1), (N_PROTEINS, MAX_STORED + 6)])
def test_rejects_invalid_offsets(browse_dir, index, bad_offset):
    path = browse_dir / BROWSE_FILE
    payload = bytearray(path.read_bytes())
    struct.pack_into("<Q", payload, OFFSETS_OFF + index * 8, bad_offset)
    path.write_bytes(payload)
    with pytest.raises(ValueError, match="invalid compact neighbor browse offsets"):
        server.CompactNeighborBrowseStore(browse_dir)


@pytest.mark.parametrize("valid", [True, False])
def test_closes_single_archive_descriptor(browse_dir, monkeypatch, valid):
    path = browse_dir / BROWSE_FILE
    if not valid:
        path.write_bytes(b"invalid header")
    opened = []
    original_open = os.open

    def track_open(path, flags):
        fd = original_open(path, flags)
        opened.append((path, flags, fd))
        return fd

    with monkeypatch.context() as patch:
        patch.setattr(os, "open", track_open)
        if valid:
            store = server.CompactNeighborBrowseStore(browse_dir)
            store.close()
            store.close()
        else:
            with pytest.raises(ValueError, match="truncated.*header"):
                server.CompactNeighborBrowseStore(browse_dir)

    [(opened_path, flags, fd)] = opened
    assert opened_path == path and flags == os.O_RDONLY
    with pytest.raises(OSError):
        os.fstat(fd)


def test_empty_archive(tmp_path):
    payload = HEADER.pack(b"0PNB01\0\0", 0, 0, 0, 0, 64, 72, 72) + bytes(8)
    (tmp_path / BROWSE_FILE).write_bytes(payload)
    store = server.CompactNeighborBrowseStore(tmp_path, expected_n=0)
    try:
        assert store.offsets.tolist() == [0]
        with pytest.raises(IndexError):
            store.summary(0)
    finally:
        store.close()


def test_replacement_keeps_open_store_on_original_file(browse_dir, browse_store, browse_base, browse_state):
    path = browse_dir / BROWSE_FILE
    payload = bytearray(path.read_bytes())
    struct.pack_into("<I", payload, SUMMARY_OFF + 136 + 4, 154)
    struct.pack_into("<I", payload, EDGES_OFF, 4)
    replacement = browse_dir / "replacement"
    replacement.write_bytes(payload)
    replacement.replace(path)

    assert browse_store.summary(1)[1] == 155
    rows, _ = browse_store.slice_neighbors(1, 0, 1, browse_base, browse_state)
    assert rows[0]["dom_id"] == 3
    new_store = server.CompactNeighborBrowseStore(browse_dir)
    try:
        assert new_store.summary(1)[1] == 154
        rows, _ = new_store.slice_neighbors(1, 0, 1, browse_base, browse_state)
        assert rows[0]["dom_id"] == 4
    finally:
        new_store.close()


def test_summary(browse_store):
    assert (browse_store.n_proteins, browse_store.max_k, browse_store.total_edges) == (N_PROTEINS, 40, 205)
    assert browse_store.summary(0) == (0, 0, [])
    assert browse_store.summary(2) == (5, 3, SHORT_PROFILE)
    assert browse_store.summary(1) == (FULL_COUNT, 155, FULL_PROFILE)


def test_slice_neighbors(browse_store, browse_base, browse_state):
    def page(dom_id, offset, limit):
        return browse_store.slice_neighbors(dom_id, offset, limit, browse_base, browse_state)

    first, total = page(1, 0, 2)
    assert total == FULL_COUNT
    assert first[0] == {
        "rank": 1, "dom_id": 3, "score": 24.75, "s_norm": 0.309, "tm_q": 0.876,
        "tm_t": 0.655, "lrlddt_q": 0.432, "k_aln": 57, "reciprocal": True,
    }
    assert first[1]["rank"] == 2 and first[1]["reciprocal"] is False
    later, total = page(1, 32, 3)
    assert total == FULL_COUNT
    assert [(row["rank"], row["dom_id"]) for row in later] == [(33, 35), (34, 36), (35, 37)]
    last, total = page(1, 38, 100)
    assert total == FULL_COUNT
    assert [(row["rank"], row["dom_id"]) for row in last] == [(39, 41), (40, 42)]
    assert page(1, MAX_STORED + 1, 100) == ([], FULL_COUNT)
    assert page(0, 0, 100) == ([], 0)
    assert len(page(2, 0, 100)[0]) == 5
    browse_state.top_t = None
    assert page(1, 0, 1)[0][0]["reciprocal"] is False


def test_malformed_edge_rows(client, monkeypatch, browse_dir, browse_base, browse_state):
    path = browse_dir / BROWSE_FILE
    payload = bytearray(path.read_bytes())
    struct.pack_into("<I", payload, EDGES_OFF + 32 * 16, N_PROTEINS)
    struct.pack_into("<f", payload, EDGES_OFF + 33 * 16 + 4, float("nan"))
    struct.pack_into("<f", payload, EDGES_OFF + 34 * 16 + 4, float("inf"))
    path.write_bytes(payload)
    store = server.CompactNeighborBrowseStore(browse_dir, expected_n=N_PROTEINS)
    try:
        neighbors, total = store.slice_neighbors(1, 32, 4, browse_base, browse_state)
        assert total == FULL_COUNT
        assert [(row["rank"], row["dom_id"]) for row in neighbors] == [(34, 36), (35, 37), (36, 38)]
        assert [row["score"] for row in neighbors] == [0.0, 0.0, 33.5]
        assert [row["s_norm"] for row in neighbors[:2]] == [0.0, 0.0]

        monkeypatch.setattr(server, "NEIGHBOR_BROWSE", store)
        page = client.get(f"{PROTEIN_URL}/neighbors?offset=32&limit=4").raise_for_status().json()
        assert [row["uniprot"] for row in page["neighbors"]] == ["HIT36", "HIT37", "HIT38"]
        assert [row["score"] for row in page["neighbors"]] == [0.0, 0.0, 33.5]
        assert page["has_more"] is True
        empty_page = client.get(f"{PROTEIN_URL}/neighbors?offset=32&limit=1").raise_for_status().json()
        assert empty_page["neighbors"] == []
        assert empty_page["has_more"] is True
        next_offset = empty_page["offset"] + empty_page["limit"]
        next_page = client.get(f"{PROTEIN_URL}/neighbors?offset={next_offset}&limit=1").raise_for_status().json()
        assert [row["rank"] for row in next_page["neighbors"]] == [34]
    finally:
        store.close()


@pytest.mark.parametrize("offset,expected_neighbors", [(MAX_STORED - 1, []), (MAX_STORED - 2, ["HIT41"])])
def test_skipping_invalid_final_target_ends_pagination(client, monkeypatch, browse_dir, offset, expected_neighbors):
    path = browse_dir / BROWSE_FILE
    payload = bytearray(path.read_bytes())
    struct.pack_into("<I", payload, EDGES_OFF + (MAX_STORED - 1) * 16, N_PROTEINS)
    path.write_bytes(payload)
    store = server.CompactNeighborBrowseStore(browse_dir, expected_n=N_PROTEINS)
    try:
        monkeypatch.setattr(server, "NEIGHBOR_BROWSE", store)
        page = client.get(f"{PROTEIN_URL}/neighbors?offset={offset}").raise_for_status().json()
        assert [row["uniprot"] for row in page["neighbors"]] == expected_neighbors
        assert page["has_more"] is False
    finally:
        store.close()


@pytest.mark.parametrize("section_offset", [SUMMARY_OFF + 136, EDGES_OFF])
def test_short_read_after_open(browse_dir, browse_store, browse_base, browse_state, section_offset):
    os.truncate(browse_dir / BROWSE_FILE, section_offset + 1)
    with pytest.raises(OSError, match=f"short read of neighbor_browse.bin at byte {section_offset}"):
        browse_store.slice_neighbors(1, 0, 1, browse_base, browse_state)


def test_open_optional_store(monkeypatch, browse_dir, browse_base):
    messages = []
    for name, value in {"ATLAS": browse_dir, "BASE": browse_base, "SHARD3D": None,
                        "NEIGHBOR_BROWSE": None, "log": messages.append}.items():
        monkeypatch.setattr(server, name, value)
    try:
        server._open_neighbor_browse_store()
        assert server.NEIGHBOR_BROWSE is not None
        assert "40 hits per protein, 45 stored alignments of 205 total" in messages[-1]
        (browse_dir / BROWSE_FILE).write_bytes(b"invalid header")
        server._open_neighbor_browse_store()
        assert server.NEIGHBOR_BROWSE is None
        assert "compact neighbor browse store unavailable" in messages[-2]
        assert "only top-32 tables are loaded" in messages[-1]
    finally:
        if server.NEIGHBOR_BROWSE is not None:
            server.NEIGHBOR_BROWSE.close()


@pytest.mark.parametrize("configured_cap", [None, 36])
def test_compact_fallback_endpoints(client, monkeypatch, browse_store, configured_cap):
    if configured_cap is not None:
        monkeypatch.setattr(server, "MAX_NEIGHBORS_BROWSE", configured_cap)
    monkeypatch.setattr(server, "NEIGHBOR_BROWSE", browse_store)
    cap = min(server.MAX_NEIGHBORS_BROWSE, browse_store.max_k)

    detail = client.get(PROTEIN_URL).raise_for_status().json()
    assert len(detail["neighbors"]) == 32
    assert detail["total_3d_alignments"] == FULL_COUNT
    assert detail["n_tm_ge_05"] == 155
    assert detail["tm_profile"] == FULL_PROFILE
    assert detail["has_more"] is True and detail["deep_browse_available"] is True
    assert detail["browse_cap"] == cap

    page = client.get(f"{PROTEIN_URL}/neighbors?offset=32&limit=100").raise_for_status().json()
    assert [row["rank"] for row in page["neighbors"]] == list(range(33, cap + 1))
    assert page["neighbors"][0]["uniprot"] == "HIT35"
    assert (page["offset"], page["limit"], page["total"], page["browse_cap"]) == (32, cap - 32, FULL_COUNT, cap)
    assert page["has_more"] is False and page["deep_browse_available"] is True

    partial = client.get(f"{PROTEIN_URL}/neighbors?offset=32&limit=1").raise_for_status().json()
    assert partial["has_more"] is True
    past_cap = client.get(f"{PROTEIN_URL}/neighbors?offset=1000").raise_for_status().json()
    assert (past_cap["offset"], past_cap["limit"], past_cap["total"]) == (cap, 0, FULL_COUNT)
    assert past_cap["neighbors"] == [] and past_cap["has_more"] is False

    stats = client.get("/api/stats?compact=1").raise_for_status().json()
    assert stats["total_3d_alignments"] == 205
    assert stats["deep_browse_source"] == "neighbor_browse"


def test_top_only_endpoints_and_stats_cache(client, monkeypatch, browse_store):
    detail = client.get(PROTEIN_URL).raise_for_status().json()
    assert detail["total_3d_alignments"] == 32
    assert detail["has_more"] is False and detail["deep_browse_available"] is False

    page = client.get(f"{PROTEIN_URL}/neighbors").raise_for_status().json()
    assert page == {
        "neighbors": [], "offset": 32, "limit": server.MAX_NEIGHBORS_BROWSE - 32,
        "total": 0, "browse_cap": server.MAX_NEIGHBORS_BROWSE, "has_more": False, "deep_browse_available": False,
    }

    stats = client.get("/api/stats?compact=1").raise_for_status().json()
    assert stats["total_3d_alignments"] is None and stats["deep_browse_source"] is None
    monkeypatch.setattr(server, "NEIGHBOR_BROWSE", browse_store)
    stats = client.get("/api/stats?compact=1").raise_for_status().json()
    assert stats["total_3d_alignments"] == 205 and stats["deep_browse_source"] == "neighbor_browse"


def test_invalid_browse_cap_uses_default(monkeypatch):
    messages = []
    monkeypatch.setenv("ATLAS_MAX_NEIGHBORS_BROWSE", "many")
    monkeypatch.setattr(server, "log", messages.append)
    assert server._max_neighbors_browse() == 100
    assert len(messages) == 1 and "invalid ATLAS_MAX_NEIGHBORS_BROWSE" in messages[0]


def test_zero_cap_has_top_only_endpoints(client, monkeypatch, browse_dir):
    path = browse_dir / BROWSE_FILE
    payload = path.read_bytes()
    header = HEADER.pack(b"0PNB01\0\0", N_PROTEINS, 0, FULL_COUNT + 5, 0,
                         OFFSETS_OFF, SUMMARY_OFF, EDGES_OFF)
    path.write_bytes(header + bytes(SUMMARY_OFF - OFFSETS_OFF) + payload[SUMMARY_OFF:EDGES_OFF])
    store = server.CompactNeighborBrowseStore(browse_dir, expected_n=N_PROTEINS)
    try:
        monkeypatch.setattr(server, "NEIGHBOR_BROWSE", store)
        detail = client.get(PROTEIN_URL).raise_for_status().json()
        assert detail["browse_cap"] == 0
        assert detail["has_more"] is False and detail["deep_browse_available"] is False
        assert detail["total_3d_alignments"] == detail["n_tm_ge_05"] == len(detail["tm_profile"]) == 32
        page = client.get(f"{PROTEIN_URL}/neighbors").raise_for_status().json()
        assert page == {
            "neighbors": [], "offset": 0, "limit": 0, "total": 0,
            "browse_cap": 0, "has_more": False, "deep_browse_available": False,
        }
    finally:
        store.close()


@pytest.mark.parametrize("store_name, source", [("NEIGHBOR_BROWSE", "neighbor_browse"), ("SHARD3D", "shard3d")])
def test_stats_cache_tracks_browse_store(client, monkeypatch, store_name, source):
    def stats():
        return client.get("/api/stats?compact=1").raise_for_status().json()

    monkeypatch.setattr(server, store_name, SimpleNamespace(total_edges=205))
    assert stats()["total_3d_alignments"] == 205

    replacement = SimpleNamespace(total_edges=314)
    monkeypatch.setattr(server, store_name, replacement)
    updated = stats()
    assert updated["total_3d_alignments"] == 314 and updated["deep_browse_source"] == source
    replacement.total_edges = 400
    assert stats()["total_3d_alignments"] == 400


def test_full_store_precedence(client, monkeypatch, browse_store, browse_base, browse_state):
    shard_store = Mock(spec=server.Shard3DStore)
    shard_store.total_edges = 987
    shard_store.summary.return_value = (150, 85, [0.973, 0.701])
    shard_store.slice_neighbors.return_value = ([{"rank": 33, "dom_id": 9, "score": 99.0}], 150)
    monkeypatch.setattr(server, "SHARD3D", shard_store)
    monkeypatch.setattr(server, "NEIGHBOR_BROWSE", browse_store)

    detail = client.get(PROTEIN_URL).raise_for_status().json()
    assert detail["total_3d_alignments"] == 150
    assert detail["n_tm_ge_05"] == 85 and detail["tm_profile"] == [0.973, 0.701]
    assert detail["browse_cap"] == server.MAX_NEIGHBORS_BROWSE
    shard_store.summary.assert_called_once_with(1)

    page = client.get(f"{PROTEIN_URL}/neighbors?offset=32&limit=1").raise_for_status().json()
    assert page["total"] == 150 and page["deep_browse_available"] is True
    assert page["has_more"] is True
    assert page["neighbors"][0]["score"] == 99.0
    shard_store.slice_neighbors.assert_called_once_with(1, 32, 1, browse_base, browse_state)

    stats = client.get("/api/stats?compact=1").raise_for_status().json()
    assert stats["total_3d_alignments"] == 987 and stats["deep_browse_source"] == "shard3d"


@pytest.fixture
def stage_bundle(tmp_path):
    root = tmp_path / "source"
    atlas = root / "atlas_data"
    db = root / "db"
    phylo = tmp_path / "phylo"
    profiles = phylo / "profile_drop" / "afdb_0p_profiles"
    taxonomy = tmp_path / "taxonomy.npz"
    taxdump = tmp_path / "taxdump"
    for directory in (atlas, db, profiles, phylo / "atlas_export", phylo / "placements", phylo / "discovery", taxdump):
        directory.mkdir(parents=True)
    for name in ("coords_6f32.bin", "spectral_cluster16.u8", "deg_snorm8.u32", "u32_full2m_wnorm.npy",
                 "per_query_quantiles.npz", "full_2m_svd_topo_receipt.json", "continent_annotations.json",
                 "continent_network.json", "network_roles_p_u8.bin", "network_roles_summary.json",
                 "top32_tids.u32", "incoming_domain.json"):
        (atlas / name).touch()
    connection = sqlite3.connect(atlas / "protein_meta.sqlite")
    with connection:
        connection.execute("CREATE TABLE proteins (id INTEGER PRIMARY KEY)")
    connection.close()
    for extension in ("meta", "plddt_stats.f32", "ca", "conf_u8", "aa"):
        (db / f"afdb_cluster_2m_0p_careflect.{extension}").touch()
    for name in ("catalog.tsv.gz", "manifest.json", "offsets.u64", "lengths.u32", "aa_freq.f32", "cols_cc_m50.f32"):
        (profiles / name).touch()
    taxonomy.touch()
    (taxdump / "names.dmp").touch()

    def stage(target, *options):
        return subprocess.run(
            ["bash", str(ROOT / "scripts" / "stage_vps_bundle.sh"), "--compact", *options, str(target)],
            env={**os.environ, "AFDB_ROOT": str(root), "AFDB_PHYLO_DIR": str(phylo),
                 "AFDB_TAXONOMY_NPZ": str(taxonomy), "AFDB_TAXDUMP_DIR": str(taxdump)},
            capture_output=True, text=True, timeout=15,
        )

    return atlas, stage


@pytest.mark.parametrize("present", [False, True])
def test_stage_compact_bundle_dry_run(tmp_path, stage_bundle, present):
    atlas, stage = stage_bundle
    if present:
        (atlas / BROWSE_FILE).write_bytes(b"fixture")
    (atlas / LEGACY_BROWSE_FILES[0]).write_bytes(b"legacy fixture")
    (atlas / "neighbor_browse.bak").write_bytes(b"ignore this")

    target = tmp_path / "destination"
    result = stage(target, "--dry-run")
    assert not target.exists()
    assert result.returncode == 0, result.stderr
    inventory = set(result.stdout.splitlines())
    assert {"top32_tids.u32", "incoming_domain.json"} <= inventory
    assert (BROWSE_FILE in inventory) is present
    assert not inventory.intersection((*LEGACY_BROWSE_FILES, "neighbor_browse.bak"))
    warning = f"Warning: optional neighbor_browse.bin missing in {atlas}; VPS will only serve top-32 hits"
    assert (warning in result.stderr) is (not present)


def test_stage_replaces_browse_file(tmp_path, stage_bundle, browse_dir):
    source, stage = stage_bundle
    payload = (browse_dir / BROWSE_FILE).read_bytes()
    (source / BROWSE_FILE).write_bytes(payload)
    target = tmp_path / "destination"
    archive = target / "atlas_data" / BROWSE_FILE
    archive.parent.mkdir(parents=True)
    archive.write_bytes(b"old archive")

    with archive.open("rb") as previous_file:
        result = stage(target)
        assert result.returncode == 0, result.stderr
        assert previous_file.read() == b"old archive"
    assert archive.read_bytes() == payload
    assert sorted(path.name for path in archive.parent.glob("neighbor_browse*")) == [BROWSE_FILE]


@pytest.mark.parametrize("dry_run", [False, True])
def test_stage_without_browse_cleans_only_stale_archive(tmp_path, stage_bundle, dry_run):
    _, stage = stage_bundle
    target = tmp_path / "destination"
    atlas = target / "atlas_data"
    names = (BROWSE_FILE, *LEGACY_BROWSE_FILES)
    (atlas / "backup").mkdir(parents=True)
    for name in names:
        (atlas / name).write_bytes(b"stale archive")
    preserved = (atlas / "neighbor_browse.bak", atlas / "unrelated.bin", atlas / "backup" / BROWSE_FILE)
    for path in preserved:
        path.write_bytes(b"keep this")

    options = ("--dry-run",) if dry_run else ()
    result = stage(target, *options)
    assert result.returncode == 0, result.stderr
    assert "Warning: optional neighbor_browse.bin missing" in result.stderr
    for name in names:
        path = atlas / name
        if dry_run:
            assert path.read_bytes() == b"stale archive"
        else:
            assert not path.exists()
    for path in preserved:
        assert path.read_bytes() == b"keep this"
