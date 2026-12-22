"""Contract checks for deep alignment. Set DEEP_MSA_LIVE_URL for live tests.

Run directly with ``python tests/test_deep_msa.py`` or with pytest.
"""
import ctypes
import os
from pathlib import Path
import sys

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
        for block in row['blocks']:
            assert 1 <= block['q_start'] <= block['q_end']
            assert 1 <= block['t_start'] <= block['t_end']
            assert block['n_aligned'] > 0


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


if __name__ == '__main__':
    raise SystemExit(pytest.main([__file__, *sys.argv[1:]]))
