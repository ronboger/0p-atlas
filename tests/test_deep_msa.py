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


def test_multidomain_remote_eligibility_and_extent_ranking():
    import phylo_store

    # Query 0 (L=450) vs:
    #  1: large multi-domain remote descendant (L=1200, k=300, tm_q=0.29, lr_q=0.26) -> passes multidomain_remote
    #  2: tiny 40-aa sub-motif fragment (L=40, k=36, tm_t=0.82, lr_t=0.55) -> passes strong, lower extent rank
    #  3: cross-fold noise (L=1200, k=300, tm_q=0.19, lr_q=0.18) -> rejected
    #  4: corrupt kh > k (conf > 1.0) -> rejected to match C++ builder
    lengths = np.array([450, 1200, 40, 1200, 1200], dtype=np.uint16)
    row = {
        'tids': np.array([1, 2, 3, 4], dtype=np.uint32),
        'tm_q': np.array([0.29, 0.07, 0.19, 0.45], dtype=np.float32),
        'tm_t': np.array([0.12, 0.82, 0.08, 0.20], dtype=np.float32),
        'lr_q': np.array([0.26, 0.30, 0.18, 0.40], dtype=np.float32),
        'lr_t': np.array([0.20, 0.55, 0.14, 0.25], dtype=np.float32),
        'k': np.array([300, 36, 300, 80], dtype=np.uint16),
        'kh': np.array([240, 34, 240, 81], dtype=np.uint16),
    }
    edges = {tid: metrics for tid, _, _, metrics in phylo_store._eligible_deep_edges(row, 0, lengths)}
    assert set(edges) == {1, 2}
    assert edges[1]['rank_score'] > edges[2]['rank_score']

    # Short displayed query (L=100) matching a larger host (L=299 vs L=300) must NOT receive
    # an extent penalty, whereas a large query (L=300) matching a 100-aa fragment (k=60) MUST.
    short_lengths = np.array([100, 299, 300], dtype=np.uint16)
    short_row = {
        'tids': np.array([1, 2], dtype=np.uint32),
        'tm_q': np.array([0.50, 0.50], dtype=np.float32),
        'tm_t': np.array([0.20, 0.20], dtype=np.float32),
        'lr_q': np.array([0.45, 0.45], dtype=np.float32),
        'lr_t': np.array([0.20, 0.20], dtype=np.float32),
        'k': np.array([60, 60], dtype=np.uint16),
        'kh': np.array([50, 50], dtype=np.uint16),
    }
    short_edges = {tid: m['rank_score'] for tid, _, _, m in phylo_store._eligible_deep_edges(short_row, 0, short_lengths)}
    assert short_edges[1] == pytest.approx(short_edges[2])

    # Large displayed query (L=300) vs 100-aa fragment (k=60) gets 0.6x extent scaling,
    # whereas L=299 vs the same 100-aa fragment gets full weight (1.0x), verifying the >=300 cutoff.
    frag_row = {
        'tids': np.array([1], dtype=np.uint32),
        'tm_q': np.array([0.20], dtype=np.float32),
        'tm_t': np.array([0.50], dtype=np.float32),
        'lr_q': np.array([0.20], dtype=np.float32),
        'lr_t': np.array([0.45], dtype=np.float32),
        'k': np.array([60], dtype=np.uint16),
        'kh': np.array([50], dtype=np.uint16),
    }
    score_299 = next(phylo_store._eligible_deep_edges(frag_row, 0, np.array([299, 100], dtype=np.uint16)))[3]['rank_score']
    score_300 = next(phylo_store._eligible_deep_edges(frag_row, 0, np.array([300, 100], dtype=np.uint16)))[3]['rank_score']
    assert score_299 == pytest.approx(short_edges[2])
    assert score_300 == pytest.approx(0.6 * score_299)


def test_quantized_incoming_threshold_roundtrip():
    import phylo_store

    # Test exact uint8 lround(255 * T) boundaries vs one byte below for every lower gate:
    #   rescue: tm=0.28 -> 71/255, lr=0.38 -> 97/255
    #   multidomain: tm=0.26 -> 66/255, lr=0.28 -> 71/255 (sum=137/255=0.5373 >= 0.54-2*eps=0.5361)
    #   multidomain sum reject: tm=66/255 (>=0.26) & lr=59/255 (>=0.23), but sum=125/255=0.4902 < 0.54-2*eps
    #   peer: tm=0.26 -> 66/255, lr=0.28 -> 71/255
    lengths = np.array([400, 1200, 1200, 1200, 1200, 400, 400, 1200], dtype=np.uint16)
    row = {
        'tids': np.array([1, 2, 3, 4, 5, 6, 7], dtype=np.uint32),
        'tm_q': np.array([71 / 255, 70 / 255, 66 / 255, 65 / 255, 66 / 255, 65 / 255, 66 / 255], dtype=np.float32),
        'tm_t': np.array([0.10, 0.10, 0.10, 0.10, 66 / 255, 65 / 255, 0.10], dtype=np.float32),
        'lr_q': np.array([97 / 255, 97 / 255, 71 / 255, 71 / 255, 71 / 255, 71 / 255, 59 / 255], dtype=np.float32),
        'lr_t': np.array([0.10, 0.10, 0.10, 0.10, 71 / 255, 71 / 255, 0.10], dtype=np.float32),
        'k': np.array([130, 130, 260, 260, 180, 180, 260], dtype=np.uint16),
        'kh': np.array([100, 100, 200, 200, 140, 140, 200], dtype=np.uint16),
    }
    strict = {tid for tid, *_ in phylo_store._eligible_deep_edges(row, 0, lengths, quantized=False)}
    quant = {tid for tid, *_ in phylo_store._eligible_deep_edges(row, 0, lengths, quantized=True)}
    assert strict == set()
    assert quant == {1, 3, 5}
    assert 7 not in quant


def test_diverse_deep_hits_role_balance_prevents_fragment_starvation():
    import phylo_store

    hits = []
    spans = []
    # 20 distinct compact-domain fragment span clusters
    for i in range(20):
        hits.append(phylo_store._DeepHit(i + 1, 70, None, 'compact_domain', 'out',
                                         (i * 20, i * 20 + 60), (0, 60), {'rank_score': 0.50 - i * 0.005}))
        spans.append([(i * 20, i * 20 + 60)])
    # 6 larger-host full-spanning relatives (all sharing the full query span)
    for j in range(6):
        hits.append(phylo_store._DeepHit(100 + j, 1100, None, 'larger_host', 'out',
                                         (10, 440), (50, 1050), {'rank_score': 0.45 - j * 0.01}))
        spans.append([(10, 440)])
    # 4 distant-homolog full-spanning relatives
    for j in range(4):
        hits.append(phylo_store._DeepHit(200 + j, 480, None, 'distant_homolog', 'out',
                                         (10, 440), (10, 470), {'rank_score': 0.46 - j * 0.01}))
        spans.append([(10, 440)])

    chosen = phylo_store._diverse_deep_hits(hits, spans, limit=18)
    roles = [hits[i].role for i in chosen]
    assert len(chosen) == 18
    assert roles.count('larger_host') == 6
    assert roles.count('distant_homolog') == 4
    assert roles.count('compact_domain') == 8


def test_diverse_deep_hits_same_role_incoming_and_boundary_cases():
    import phylo_store

    # 1. Same-role outgoing vs incoming competition on identical span cluster (SpCas9 vs IscB):
    # 4 higher-ranked outgoing compact_domain hits must not starve 1 incoming compact_domain hit.
    hits = [
        phylo_store._DeepHit(10 + i, 500, None, 'compact_domain', 'out',
                             (700, 1150), (0, 450), {'rank_score': 0.60 - i * 0.01})
        for i in range(4)
    ]
    hits.append(phylo_store._DeepHit(99, 402, None, 'compact_domain', 'in',
                                     (710, 1140), (0, 390), {'rank_score': 0.30}))
    hits.append(phylo_store._DeepHit(200, 1500, None, 'distant_homolog', 'out',
                                     (10, 1300), (10, 1300), {'rank_score': 0.45}))
    spans = [[h.q_span] for h in hits]
    chosen = phylo_store._diverse_deep_hits(hits, spans, limit=4)
    chosen_ids = {hits[i].dom_id for i in chosen}
    assert 99 in chosen_ids
    assert 200 in chosen_ids

    # 2. Small limit=4 binds full_span_cap=2 (failing if full_span_cap=8) AND verifies
    # multi-span deferral: hits 1 & 2 saturate c0 at cap=2, so on c1's 2nd turn multi-span
    # hit 4 ([c0, c1]) is deferred and c1-only hit 5 is selected ([1, 3, 2, 5] vs [1, 3, 2, 4]).
    lh_hits = [
        phylo_store._DeepHit(1, 1200, None, 'larger_host', 'out', (10, 200), (10, 200), {'rank_score': 0.55}),
        phylo_store._DeepHit(2, 1200, None, 'larger_host', 'out', (10, 200), (10, 200), {'rank_score': 0.54}),
        phylo_store._DeepHit(3, 1200, None, 'larger_host', 'out', (300, 490), (300, 490), {'rank_score': 0.53}),
        phylo_store._DeepHit(4, 1200, None, 'larger_host', 'out', (10, 200), (10, 200), {'rank_score': 0.52}),
        phylo_store._DeepHit(5, 1200, None, 'larger_host', 'out', (300, 490), (300, 490), {'rank_score': 0.40}),
    ]
    lh_spans = [[(10, 200)], [(10, 200)], [(300, 490)], [(10, 200), (300, 490)], [(300, 490)]]
    lh_chosen = phylo_store._diverse_deep_hits(lh_hits, lh_spans, limit=4)
    assert [lh_hits[i].dom_id for i in lh_chosen] == [1, 3, 2, 5]

    # 3. Unknown-span (top32) hits preserve FIFO order without consuming span quota.
    unk_hits = [
        phylo_store._DeepHit(i, 500, None, 'distant_homolog', 'out', None, None, {'rank_score': 0.5 - i * 0.01})
        for i in range(5)
    ]
    assert phylo_store._diverse_deep_hits(unk_hits, [[] for _ in unk_hits], limit=3) == [0, 1, 2]

    # 4. Ineligible outgoing row must NOT relabel a valid incoming hit as "both" or starve it.
    lengths = np.array([1368, 500, 500, 500, 500, 402], dtype=np.uint16)
    outgoing_row = {
        'tids': np.array([1, 2, 3, 4, 5], dtype=np.uint32),
        'tm_q': np.array([0.20, 0.20, 0.20, 0.20, 0.05], dtype=np.float32),
        'tm_t': np.array([0.70, 0.68, 0.66, 0.64, 0.10], dtype=np.float32),
        'lr_q': np.array([0.20, 0.20, 0.20, 0.20, 0.05], dtype=np.float32),
        'lr_t': np.array([0.60, 0.58, 0.56, 0.54, 0.10], dtype=np.float32),
        'k': np.array([400, 400, 400, 400, 100], dtype=np.uint16),
        'kh': np.array([350, 350, 350, 350, 60], dtype=np.uint16),
        'q_start': np.array([700, 700, 700, 700, 700], dtype=np.uint16),
        'q_end': np.array([1150, 1150, 1150, 1150, 800], dtype=np.uint16),
        't_start': np.array([0, 0, 0, 0, 0], dtype=np.uint16),
        't_end': np.array([400, 400, 400, 400, 100], dtype=np.uint16),
    }
    incoming_row = {
        'tids': np.array([5], dtype=np.uint32),
        'tm_q': np.array([0.11], dtype=np.float32),
        'tm_t': np.array([74 / 255], dtype=np.float32),
        'lr_q': np.array([0.20], dtype=np.float32),
        'lr_t': np.array([67 / 255], dtype=np.float32),
        'k': np.array([255], dtype=np.uint16),
        'kh': np.array([216], dtype=np.uint16),
        'q_start': np.array([728], dtype=np.uint16),
        'q_end': np.array([1200], dtype=np.uint16),
        't_start': np.array([10], dtype=np.uint16),
        't_end': np.array([380], dtype=np.uint16),
    }
    store = phylo_store.PhyloStore.__new__(phylo_store.PhyloStore)
    store._atlas = SimpleNamespace(family_id_for_protein=lambda _: None)
    store._deep_placements = lambda *_: ()
    state = SimpleNamespace(base=SimpleNamespace(L=lengths))
    shards = SimpleNamespace(domain_edges=lambda _: outgoing_row)
    inc = SimpleNamespace(incoming_edges=lambda _: incoming_row)
    cands, _ = store._deep_candidates(0, state, shards=shards, incoming=inc)
    hit5 = next(h for h in cands if h.dom_id == 5)
    assert hit5.direction == 'in'
    picked = phylo_store._diverse_deep_hits(cands, [[h.q_span] for h in cands], limit=4)
    assert 5 in {cands[i].dom_id for i in picked}


def test_native_builder_reservation_dedup_and_manifest(tmp_path):
    import json
    import struct
    import subprocess

    builder = ROOT / 'bin' / 'build_incoming_domain_edges'
    if not builder.exists():
        pytest.skip('native incoming domain builder unavailable')

    # Synthetic 4-protein dataset: target 0 (L=1200), sources 1,2,3 (L=450)
    # Source 1 has k=220 (qualifies for BOTH span_bin slot AND substantial k>=160 reserved slot),
    # verifying reservation deduplication emits source 1 only once.
    n = 4
    lengths = np.array([1200, 450, 450, 450], dtype='<u2')
    meta_path = tmp_path / 'meta.bin'
    hdr = bytearray(64)
    hdr[0:6] = b'0PDBv4'
    struct.pack_into('<I', hdr, 8, n)
    recs = bytearray(n * 32)
    for i, L in enumerate(lengths):
        struct.pack_into('<H', recs, i * 32 + 14, int(L))
    meta_path.write_bytes(bytes(hdr) + bytes(recs))

    shards_dir = tmp_path / 'shards'
    shards_dir.mkdir()
    np.array([1, 2, 3], dtype='<u4').tofile(shards_dir / 'shard_00.qids.u32')
    np.array([0, 1, 2, 3], dtype='<u8').tofile(shards_dir / 'shard_00.offsets.u64')
    np.array([0, 0, 0], dtype='<u4').tofile(shards_dir / 'shard_00.tids.u32')
    np.array([0.46, 0.46, 0.30], dtype='<f4').tofile(shards_dir / 'shard_00.tm.f32')
    np.array([0.16, 0.14, 0.11], dtype='<f4').tofile(shards_dir / 'shard_00.tm_t.f32')
    np.array([0.36, 0.36, 0.28], dtype='<f4').tofile(shards_dir / 'shard_00.lddt.f32')
    np.array([0.14, 0.12, 0.10], dtype='<f4').tofile(shards_dir / 'shard_00.lrlddt_t.f32')
    np.array([280, 230, 290], dtype='<u2').tofile(shards_dir / 'shard_00.k.u16')
    np.array([220, 180, 230], dtype='<u2').tofile(shards_dir / 'shard_00.kh.u16')
    np.array([10, 10, 10], dtype='<u2').tofile(shards_dir / 'shard_00.q_start.u16')
    np.array([289, 239, 299], dtype='<u2').tofile(shards_dir / 'shard_00.q_end.u16')
    np.array([100, 110, 800], dtype='<u2').tofile(shards_dir / 'shard_00.t_start.u16')
    np.array([379, 339, 1089], dtype='<u2').tofile(shards_dir / 'shard_00.t_end.u16')

    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    subprocess.run([
        str(builder), '--shards', str(shards_dir), '--meta', str(meta_path),
        '--out', str(out_dir), '--max-shards', '1', '--threads', '1', '--top-k', '4',
    ], check=True)
    manifest = json.loads((out_dir / 'incoming_domain.json').read_text())
    assert manifest['n_edges'] == 3
    assert manifest['selection']['max_shards'] == 1
    assert manifest['selection']['unplaced_bucket_cap'] == 6
    assert manifest['selection']['unplaced_tiny_cap'] == 2
    assert manifest['selection']['family_map_used'] is False
    assert manifest['stats']['eligible_by_class_overlapping'] is True

    import phylo_store
    store = phylo_store.IncomingDomainStore(out_dir, n)
    try:
        edges = store.incoming_edges(0)
        assert edges is not None
        assert len(edges['tids']) == len(set(edges['tids'].tolist())) == 3
    finally:
        store.close()


if __name__ == '__main__':
    raise SystemExit(pytest.main([__file__, *sys.argv[1:]]))
