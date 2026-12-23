"""Neighborhood MSAs project hits onto the query and can omit target residues."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import phylo_store as atlas


def test_neighborhood_keeps_exact_hit_indices(monkeypatch):
    store = atlas.PhyloStore.__new__(atlas.PhyloStore)
    store._core_loss_available = False
    store._blas_threads = None
    store._gotoh = None
    store._tm_row = lambda i, state: {1: .8}
    store._neighborhood_members = lambda i, state, limit: ([0, 1], {1: .8})
    store._member_brief = lambda i, state, metadata: {
        "uniprot": ("Q", "H")[i], "L": (4, 6)[i], "title": "", "organism": "",
        "superkingdom_name": "Bacteria", "is_human": False,
    }

    def chain(i, length):
        return np.eye(length, 6, dtype=np.float32), np.arange(length), np.ones(length)

    store._residues = SimpleNamespace(chain=chain)
    # Two leading target residues and an internal insertion are absent in the projection.
    mapping = np.array([2, -1, 4, 5], dtype=np.int32)
    monkeypatch.setattr(atlas, "_numpy_gotoh", lambda scores: mapping)
    monkeypatch.setattr(atlas, "_distance_tree", lambda d, names: ("(H:1,Q:1);", [1, 0]))
    state = SimpleNamespace(cached_meta=lambda ids: {})
    with ThreadPoolExecutor(2) as pool:
        store._residue_pool = store._align_pool = pool
        result = store._compute_neighborhood_phylo(0, state, 2)

    hit, query = result["aligned_seqs"]
    assert query["is_query"] and query["seq"] == "ARND"
    assert hit["uniprot"] == "H" and hit["L"] == 6
    assert hit["target_index"] == [2, -1, 4, 5]
    assert hit["seq"] == "N-CQ"
    assert result["msa_tracks"]["msa_width"] == len(query["seq"])
