"""Contract checks for deep alignment. Set DEEP_MSA_LIVE_URL for live tests.

Run directly with ``python tests/test_deep_msa.py`` or with pytest.
"""
import ctypes
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def kernel(name):
    try:
        fn = getattr(ctypes.CDLL(str(ROOT / 'bin/libfast_star_msa.so')), name)
    except (OSError, AttributeError):
        pytest.skip(f'native kernel {name} unavailable')
    arrf = np.ctypeslib.ndpointer(dtype=np.float32, flags='C_CONTIGUOUS')
    arri = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')
    n_penalties = 4 if name.endswith('_deep') else 2
    fn.argtypes = [arrf, ctypes.c_int, ctypes.c_int] + [ctypes.c_float] * n_penalties + [arri]
    fn.restype = ctypes.c_int
    return fn


def align(fn, scores, *penalties):
    scores = np.ascontiguousarray(scores, dtype=np.float32)
    mapping = np.full(scores.shape[0], -1, dtype=np.int32)
    assert fn(scores, *scores.shape, *penalties, mapping) == 0
    mapped = mapping[mapping >= 0]
    assert np.all(mapped < scores.shape[1])
    assert np.all(np.diff(mapped) > 0)
    return mapping


@pytest.mark.parametrize('transpose', [False, True])
def test_split_domain_native(transpose):
    deep, single = kernel('gotoh_local_deep'), kernel('gotoh_local')
    score = np.full((1368, 400), -10, dtype=np.float32)
    for q, t in [(100, 20), (900, 220)]:
        score[q + np.arange(150), t + np.arange(150)] = 3
    if transpose:
        score = score.T.copy()
    d = align(deep, score, 21, 2.1, 90, .15)
    s = align(single, score, 21, 2.1)
    assert np.count_nonzero(d >= 0) >= 290
    assert np.count_nonzero(s >= 0) <= 160


def test_native_reference_parity():
    deep = kernel('gotoh_local_deep')
    import phylo_store
    reference = getattr(phylo_store, '_numpy_gotoh_deep', None)
    if reference is None:
        pytest.skip('NumPy deep reference unavailable')
    rng = np.random.default_rng(731)
    for shape in [(12, 17), (30, 24), (1, 1)]:
        score = rng.normal(0, 3, shape).astype(np.float32)
        actual = align(deep, score, 21, 2.1, 90, .15)
        np.testing.assert_array_equal(actual, reference(score))


LIVE_URL = os.environ.get('DEEP_MSA_LIVE_URL')


@pytest.mark.skipif(not LIVE_URL, reason='set DEEP_MSA_LIVE_URL to a live Atlas server')
@pytest.mark.parametrize('accession', ['Q99ZW2', 'U2UMQ6'])
def test_live_deep_contract(accession):
    import json
    from urllib.request import urlopen
    with urlopen(f'{LIVE_URL.rstrip("/")}/api/phylo/deep/{accession}?limit=24', timeout=180) as response:
        data = json.load(response)
    assert data['family_id'] == f'deep:{accession}'
    assert data['source'] == 'deep_3d'
    assert data['query_uniprot'] == accession
    assert data['caveat']
    assert set(data['retrieval']) >= {'outgoing_available', 'incoming_available', 'placements_available', 'truncated'}
    assert data['trees']['default_tree'] is None
    assert data['msa_tracks']['core_loss_cols'] == []
    assert data['track_units'] == {'aa_entropy': 'bits', 'mean_conf': 'clipped_plddt'}
    for row in data['aligned_seqs']:
        assert set(row) >= {'blocks', 'role', 'direction', 'tm_q', 'tm_t', 'lrlddt_q', 'lrlddt_t', 'k', 'kh', 'edge_q_span', 'seq'}
        if not row['is_query']:
            indices = np.array(row['target_index'])
            np.testing.assert_array_equal(indices >= 0, [aa != '-' for aa in row['seq']])
            assert np.all((indices >= -1) & (indices < row['L']))
            assert np.all(np.diff(indices[indices >= 0]) > 0)
            assert np.count_nonzero(indices >= 0) == sum(block['n_aligned'] for block in row['blocks'])
        for block in row['blocks']:
            assert 1 <= block['q_start'] <= block['q_end']
            assert 1 <= block['t_start'] <= block['t_end']
            assert block['n_aligned'] > 0


def test_superpose_preserves_selected_pairs(monkeypatch):
    """Internal gaps on both sides must survive fitting and the HTTP round trip."""
    from fastapi.testclient import TestClient
    import server

    xyz = np.array([[0., 0, 0], [1, 0, 0], [1, 1, 0], [2, 1, 0], [2, 1, 1], [2, 2, 1]])

    def chain(acc, exact=False):
        return dict(uniprot=acc, ca=xyz.copy(), seq='ACDEFG', plddt=np.ones(6), title='',
                    plddt_source='pdb', coord_source='pdb')

    monkeypatch.setattr(server, 'load_chain', chain)
    client = TestClient(server.app)
    path = '/api/superpose/A/B'
    original = client.get(path).json()
    assert original['n_aligned'] == 6
    assert original['a']['seq'] == original['b']['seq'] == 'ACDEFG'

    def fit(mapping, length=6):
        return client.post(path, json={'target_index': mapping, 'target_length': length})

    mapping = [0, -1, 1, 3, -1, 5]
    result = fit(mapping).json()
    assert result['pairs'] == [[0, 0], [2, 1], [3, 3], [5, 5]]
    assert result['seq_identity'] == .75
    assert len(result['pair_dist']) == result['n_aligned'] == 4
    assert fit(mapping, 7).status_code == 422
    for invalid in (mapping[:-1], [-1] * 6, [0, 1, 1, 3, 4, 5], [1, 0, 2, 3, 4, 5],
                    [0, 1, 2, -2, 4, 5], [0, 1, 2, 3, 4, 6], [False, 1, 2, 3, 4, 5]):
        assert fit(invalid).status_code == 422

    # Oversized body must fail with 413 before JSON parsing
    huge = b'{"target_index":[' + b'0,' * 150000 + b'0],"target_length":6}'
    assert client.post(path, content=huge, headers={'content-type': 'application/json'}).status_code == 413

    # Coincident / collinear coordinates must fail with 422 instead of returning an underdetermined fit
    collinear = np.array([[0., 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0], [4, 0, 0], [5, 0, 0]])
    monkeypatch.setattr(
        server, 'load_chain',
        lambda acc, exact=False: dict(uniprot=acc, ca=collinear.copy(), seq='ACDEFG',
                                      plddt=np.ones(6), title='', plddt_source='pdb', coord_source='pdb'),
    )
    assert fit(mapping).status_code == 422


def test_pair_frame_keeps_query_stationary():
    """Reconstruct both chains in the centered query frame after a nontrivial fit."""
    import time
    import server

    def chain(name, points):
        return dict(uniprot=name, ca=points, seq='A' * len(points), plddt=np.ones(len(points)),
                    title='', plddt_source='pdb', coord_source='pdb')

    query = np.array([[9., 5, 4], [10, 5, 4], [10, 6, 4], [11, 6, 4], [11, 6, 5]])
    target = np.array([[1., 4, -2], [2, 5, -2], [3, 6, -3], [4, 7, -3]])
    pairs = np.array([[0, 0], [2, 1], [3, 3]])
    rotation = np.array([[0., -1, 0], [0, 0, 1], [-1, 0, 0]])
    translation = np.array([6., 2., -4.])
    fit = server._superposition_result(chain('A', query), chain('B', target), pairs,
                                       .5, rotation, translation, time.time(), 'test fit')
    frame = fit['query_frame']

    def restored(side):
        coords = np.array(fit[side]['ca']).reshape(-1, 3)
        return (coords - frame['origin']) @ frame['rotation']

    np.testing.assert_allclose(restored('a'), query - query.mean(axis=0), atol=.001)
    expected = (target - translation) @ rotation - query.mean(axis=0)
    np.testing.assert_allclose(restored('b'), expected, atol=.001)
    distances = np.linalg.norm(restored('a')[pairs[:, 0]] - restored('b')[pairs[:, 1]], axis=1)
    np.testing.assert_allclose(distances, fit['pair_dist'], atol=.006)
    # /api/ca must center the query identically to query_frame.
    ca_centered = np.round(query - query.mean(axis=0), 3)
    np.testing.assert_allclose(restored('a'), ca_centered, atol=.002)


def test_reverse_csr_wire_format(tmp_path):
    """Exercise the specified byte layout independently of the optional builder."""
    import json
    import struct

    record = struct.Struct('<I4H2H4B')
    assert record.size == 20
    rows = [(7, 11, 210, 301, 500, 195, 130, 201, 180, 155, 140),
            (9, 2, 61, 41, 100, 58, 42, 100, 110, 120, 130)]
    offsets = np.array([0, 0, 2, 2], dtype='<u4')
    (tmp_path / 'incoming_domain.offsets.u32').write_bytes(offsets.tobytes())
    (tmp_path / 'incoming_domain.edges.bin').write_bytes(b''.join(record.pack(*row) for row in rows))
    (tmp_path / 'incoming_domain.json').write_text(json.dumps({'schema': 'afdb_incoming_domain_v1'}))
    read_offsets = np.fromfile(tmp_path / 'incoming_domain.offsets.u32', dtype='<u4')
    data = (tmp_path / 'incoming_domain.edges.bin').read_bytes()
    assert list(read_offsets) == [0, 0, 2, 2]
    assert len(data) == 20 * read_offsets[-1]
    assert list(record.iter_unpack(data)) == rows
    assert json.loads((tmp_path / 'incoming_domain.json').read_text())['schema'] == 'afdb_incoming_domain_v1'


@pytest.mark.parametrize('resident_tm_t', [True, False])
def test_top32_deep_candidates(tmp_path, monkeypatch, resident_tm_t):
    import phylo_store

    lengths = np.array([1000, 400, 950, 200, 430, 410], dtype=np.uint16)

    def column(values, dtype):
        data = np.zeros((len(lengths), len(values)), dtype=dtype)
        data[1] = values
        return data

    state = SimpleNamespace(
        base=SimpleNamespace(L=lengths),
        top_t=column([2, 3, 4, 5, 0, 2**32 - 1, 1], np.uint32),
        top_tm_q=column([.40, .13, .27, .45, .43, .45, 1], np.float32),
    )
    tm_t = column([.19, .31, .29, .46, .22, .45, 1], '<f4')
    lr_q = column([.32, .45, .30, np.nan, .38, .45, 1], np.float32)
    k = column([145, 65, 168, 200, 150, 200, 400], np.uint16)
    kh = column([86, 42, 115, 150, 70, 150, 400], np.uint16)
    if resident_tm_t:
        state.top_tm_t, state.top_lrlddt_q = tm_t, lr_q
        state.top_k, state.top_kh = k, kh
    else:
        state.top_lr_q, state.top_k_aln, state.top_kh_aln = lr_q, k, kh
        path = tmp_path / 'top32_tm_t.f32'
        tm_t.tofile(path)
        monkeypatch.setattr(phylo_store, '_TOP32_TM_T', path)

    store = phylo_store.PhyloStore.__new__(phylo_store.PhyloStore)
    store._atlas = SimpleNamespace(family_id_for_protein=lambda _: None)
    store._deep_placements = lambda *_: ()
    hits, available = store._deep_candidates(1, state, shards=None, incoming=None)
    by_id = {hit.dom_id: hit for hit in hits}
    assert available
    assert {tid: hit.role for tid, hit in by_id.items()} == {
        2: 'larger_host', 3: 'compact_domain', 4: 'distant_homolog',
    }
    assert all(hit.direction == 'out' for hit in hits)
    assert all(hit.q_span is None and hit.t_span is None for hit in hits)
    assert by_id[2].metrics['tm_q'] == pytest.approx(.40)
    assert by_id[2].metrics['lr_q'] == pytest.approx(.32)
    assert by_id[2].metrics['lr_t'] is None

    exact = {key: np.array(values) for key, values in {
        'tids': [2, 3], 'tm_q': [.39, .13], 'tm_t': [.18, .31],
        'lr_q': [.31, .45], 'lr_t': [.29, .20], 'k': [145, 65], 'kh': [86, 42],
        'q_start': [10, 10], 'q_end': [154, 74], 't_start': [200, 15], 't_end': [344, 79],
    }.items()}
    shards = SimpleNamespace(domain_edges=lambda _: exact)
    hits, available = store._deep_candidates(1, state, shards, incoming=None)
    by_id = {hit.dom_id: hit for hit in hits}
    assert available and set(by_id) == {2, 4}
    assert by_id[2].q_span == (10, 154)
    assert by_id[2].t_span == (200, 344)
    assert by_id[2].metrics['lr_t'] == pytest.approx(.29)
    assert by_id[4].q_span is None

    state.top_tm_q = None
    assert store._deep_candidates(1, state, shards=None, incoming=None) == ([], False)


def test_distance_tree_bmel_and_nj_fallback(monkeypatch):
    import phylo_store

    rng = np.random.default_rng(42)
    for n in (1, 2, 3, 4, 12, 24):
        pts = rng.normal(size=(n, 5))
        D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
        names = [f'P{i:04d}' for i in range(n)]
        D_copy = D.copy()
        nwk, order = phylo_store._distance_tree(D, names)
        np.testing.assert_array_equal(D, D_copy)
        assert nwk.endswith(';')
        assert sorted(order) == list(range(n))
        for name in names:
            assert name in nwk

    # Identical (all-zero) distances must still produce a valid rooted tree
    D0 = np.zeros((5, 5))
    nwk0, order0 = phylo_store._distance_tree(D0, [f'Z{i}' for i in range(5)])
    assert nwk0.endswith(';') and sorted(order0) == list(range(5))

    # Missing bmel must fall back cleanly to _neighbor_joining
    pts = rng.normal(size=(10, 4))
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    names = [f'Q{i}' for i in range(10)]
    monkeypatch.setitem(sys.modules, 'bmel', None)
    assert phylo_store._distance_tree(D, names) == phylo_store._neighbor_joining(D, names)


if __name__ == '__main__':
    raise SystemExit(pytest.main([__file__, *sys.argv[1:]]))
