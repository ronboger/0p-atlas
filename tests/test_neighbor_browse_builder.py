import math
from pathlib import Path
import struct
import subprocess

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
BUILDER = ROOT / "bin/build_neighbor_browse"
COUNTS = [0, 5, 32, 64, 70, 150, 1, 65]
N_PROTEINS = len(COUNTS) + 1
BROWSE_FILE = 'neighbor_browse.bin'
HEADER = struct.Struct('<8sQQQQQQQ')
EDGE = np.dtype([('tid', '<u4'), ('score', '<f4'), ('tm_q', '<u2'),
                 ('tm_t', '<u2'), ('ld_q', '<u2'), ('k', '<u2')])
SUMMARY = np.dtype([('cnt', '<u4'), ('strong', '<u4'), ('profile', '<u2', (64,))])


@pytest.fixture(scope="session", autouse=True)
def build_neighbor_browse():
    if not BUILDER.is_file():
        subprocess.run(["make", "build_neighbor_browse"], cwd=ROOT, check=True)


def quantize(value, scale, ceiling, cap):
    x = float(value)
    if not math.isfinite(x) or x <= 0:
        return 0
    if x >= np.float32(ceiling):
        return cap
    return min(cap, math.floor(x * scale + 0.5))


def make_shards(path, counts=COUNTS):
    path.mkdir()
    expected = {}
    for shard, qids in enumerate(([4, 0, 2, 6], [5, 1, 3, 7])):
        offsets = [0]
        cols = {name: [] for name in ('tids.u32', 'scores3d.f32', 'tm.f32',
                                       'tm_t.f32', 'lddt.f32', 'k.u16')}
        for q in qids:
            n = counts[q]
            tm = np.array([((i * 17 + q) % 120) / 100 for i in range(n)], dtype='<f4')
            if n >= 5:
                tm[:5] = [np.nan, np.inf, -np.inf, -0.1, 0.5]
            values = {
                'tids.u32': (np.arange(n, dtype='<u4') + q + 1) % N_PROTEINS,
                'scores3d.f32': np.arange(n, dtype='<f4') / 7,
                'tm.f32': tm,
                'tm_t.f32': np.array([i / 30 for i in range(n)], dtype='<f4'),
                'lddt.f32': np.array([i / 23 for i in range(n)], dtype='<f4'),
                'k.u16': np.arange(n, dtype='<u2') + 7,
            }
            expected[q] = values
            for name, arr in values.items():
                cols[name].extend(arr)
            offsets.append(offsets[-1] + n)
        prefix = path / f'shard_{shard:02d}'
        np.asarray(qids, dtype='<u4').tofile(f'{prefix}.qids.u32')
        np.asarray(offsets, dtype='<u8').tofile(f'{prefix}.offsets.u64')
        for name, values in cols.items():
            dtype = '<' + name.rsplit('.', 1)[1].replace('u32', 'u4').replace('u16', 'u2').replace('f32', 'f4')
            np.asarray(values, dtype=dtype).tofile(f'{prefix}.{name}')
    return expected


def run_builder(shards, out, *args, max_shards=2, check=True):
    return subprocess.run([str(BUILDER), '--shards', str(shards), '--out', str(out),
                           '--threads', '2', '--max-shards', str(max_shards), *map(str, args)],
                          capture_output=True, text=True, check=check)


def verify(out, expected):
    assert [path.name for path in out.iterdir()] == [BROWSE_FILE]
    payload = (out / BROWSE_FILE).read_bytes()
    offsets_off = 64
    summary_off = offsets_off + (N_PROTEINS + 1) * 8
    edges_off = summary_off + N_PROTEINS * 136
    assert HEADER.unpack_from(payload) == (
        b'0PNB01\0\0', N_PROTEINS, 100, sum(COUNTS), 337, offsets_off, summary_off, edges_off,
    )
    assert len(payload) == edges_off + 337 * 16
    offsets = np.frombuffer(payload, dtype='<u8', count=N_PROTEINS + 1, offset=offsets_off)
    assert offsets.tolist() == [0, 0, 5, 37, 101, 171, 271, 272, 337, 337]
    summaries = np.frombuffer(payload, dtype=SUMMARY, count=N_PROTEINS, offset=summary_off)
    edges = np.frombuffer(payload, dtype=EDGE, offset=edges_off)
    for q, n in enumerate(COUNTS):
        vals = expected[q]
        tm = vals['tm.f32']
        assert summaries[q]['cnt'] == n
        assert summaries[q]['strong'] == np.count_nonzero(tm >= 0.5)
        indices = np.arange(n) if n <= 64 else np.linspace(0, n - 1, 64, dtype=np.int32)
        profile = [quantize(tm[i], 1000, 1, 1000) for i in indices]
        assert summaries[q]['profile'].tolist() == profile + [0] * (64 - len(profile))
        for i, edge in enumerate(edges[int(offsets[q]):int(offsets[q+1])]):
            assert edge['tid'] == vals['tids.u32'][i]
            assert edge['score'] == vals['scores3d.f32'][i]
            assert edge['tm_q'] == quantize(tm[i], 10000, 6.5535, 65535)
            assert edge['tm_t'] == quantize(vals['tm_t.f32'][i], 10000, 6.5535, 65535)
            assert edge['ld_q'] == quantize(vals['lddt.f32'][i], 10000, 6.5535, 65535)
            assert edge['k'] == vals['k.u16'][i]
    assert summaries[-1]['cnt'] == 0
    assert not summaries[-1]['profile'].any()


def test_build_and_overwrite(tmp_path):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    expected = make_shards(shards)
    run_builder(shards, out, '--n-proteins', N_PROTEINS, '--max-k', 0)
    archive = out / BROWSE_FILE
    before = archive.read_bytes()
    assert HEADER.unpack_from(before)[2:5] == (0, sum(COUNTS), 0)

    meta = tmp_path / 'proteins.meta'
    meta.write_bytes(struct.pack('<8sI', b'0PDBv4', N_PROTEINS).ljust(64, b'\0') + bytes(N_PROTEINS * 32))
    with archive.open('rb') as previous_file:
        run_builder(shards, out, '--meta', meta)
        assert previous_file.read() == before
    verify(out, expected)


def test_large_archive_layout(tmp_path):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    counts = COUNTS.copy()
    counts[5] = 19000
    expected = make_shards(shards, counts)
    n_proteins, max_k = 25000, max(counts)
    run_builder(shards, out, '--n-proteins', n_proteins, '--max-k', max_k)
    payload = (out / BROWSE_FILE).read_bytes()
    magic, n, cap, total, stored, offsets_off, summary_off, edges_off = HEADER.unpack_from(payload)
    assert (magic, n, cap, total, stored) == (b'0PNB01\0\0', n_proteins, max_k, sum(counts), sum(counts))
    assert offsets_off == 64
    assert summary_off == offsets_off + (n_proteins + 1) * 8
    assert edges_off == summary_off + n_proteins * 136
    assert len(payload) == edges_off + stored * 16

    offsets = np.frombuffer(payload, dtype='<u8', count=n_proteins + 1, offset=offsets_off)
    assert offsets[:len(counts) + 1].tolist() == [0, *np.cumsum(counts)]
    assert np.all(offsets[len(counts):] == stored)
    summaries = np.frombuffer(payload, dtype=SUMMARY, count=n_proteins, offset=summary_off)
    assert summaries[5]['cnt'] == max_k
    assert summaries[-1]['cnt'] == 0
    edges = np.frombuffer(payload, dtype=EDGE, offset=edges_off)
    last_edge = edges[int(offsets[6]) - 1]
    assert last_edge['tid'] == expected[5]['tids.u32'][-1]
    assert last_edge['score'] == expected[5]['scores3d.f32'][-1]


@pytest.mark.parametrize('qid, message', [(4, 'duplicate'), (N_PROTEINS, 'out of range')])
def test_invalid_query_ids(tmp_path, qid, message):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    make_shards(shards)
    path = shards / 'shard_01.qids.u32'
    ids = np.fromfile(path, dtype='<u4')
    ids[0] = qid
    ids.tofile(path)
    result = run_builder(shards, out, '--n-proteins', N_PROTEINS, check=False)
    assert result.returncode != 0
    assert message in result.stderr


def test_missing_shard_requires_opt_in(tmp_path):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    expected = make_shards(shards)
    result = run_builder(shards, out, '--n-proteins', N_PROTEINS, max_shards=3, check=False)
    assert result.returncode != 0
    assert 'missing' in result.stderr and 'shard_02.qids.u32' in result.stderr
    run_builder(shards, out, '--n-proteins', N_PROTEINS, '--allow-missing-shards', max_shards=3)
    verify(out, expected)


@pytest.mark.parametrize('column', ['qids.u32', 'offsets.u64', 'k.u16'])
def test_sparse_mode_rejects_incomplete_shard(tmp_path, column):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    make_shards(shards)
    filename = f'shard_01.{column}'
    (shards / filename).unlink()
    result = run_builder(shards, out, '--allow-missing-shards', '--n-proteins', N_PROTEINS, check=False)
    assert result.returncode != 0
    assert 'missing' in result.stderr and filename in result.stderr


@pytest.mark.parametrize('column, dtype, value, message', [
    ('tids.u32', '<u4', N_PROTEINS, 'target ID out of range'),
    ('scores3d.f32', '<f4', float('nan'), 'non-finite score'),
    ('scores3d.f32', '<f4', float('inf'), 'non-finite score'),
    ('scores3d.f32', '<f4', -float('inf'), 'non-finite score'),
])
@pytest.mark.parametrize('existing_archive', [False, True])
def test_invalid_retained_edge(tmp_path, column, dtype, value, message, existing_archive):
    shards, out = tmp_path / 'shards', tmp_path / 'out'
    make_shards(shards)
    if existing_archive:
        run_builder(shards, out, '--n-proteins', N_PROTEINS)
        previous = (out / BROWSE_FILE).read_bytes()
    path = shards / f'shard_00.{column}'
    values = np.fromfile(path, dtype=dtype)
    values[0] = value
    values.tofile(path)
    result = run_builder(shards, out, '--n-proteins', N_PROTEINS, check=False)
    assert result.returncode != 0
    assert message in result.stderr
    if existing_archive:
        assert [path.name for path in out.iterdir()] == [BROWSE_FILE]
        assert (out / BROWSE_FILE).read_bytes() == previous
    else:
        assert list(out.iterdir()) == []
