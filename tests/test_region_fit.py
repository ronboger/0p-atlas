"""The fit can use a subset without rewriting a single alignment column."""

import numpy as np
import pytest
from fastapi.testclient import TestClient

import server


@pytest.fixture
def chains(monkeypatch):
    rng = np.random.default_rng(25)
    x = rng.normal(0, 2, (27, 3))
    y = x[:24].copy()
    y[:9] += [20, 30, -10]

    def load(acc):
        ca = x if acc == "A" else y
        return dict(uniprot=acc, ca=ca, seq="G" * len(ca), title="test",
                    plddt=np.full(len(ca), 91.0), coord_source="fixture", plddt_source="fixture")

    monkeypatch.setattr(server, "load_chain", load)
    return TestClient(server.app), dict(target_index=list(range(24)) + [-1] * 3, target_length=24)


def test_switch_pose(chains):
    client, query = chains
    path = "/api/superpose/A/B"
    old = client.post(path, json=query).json()
    assert "fit_indices" not in old
    assert old["n_close_5A"] == 15
    for sel in [list(range(9)), list(range(24))]:
        resp = client.post(path, json=dict(query, fit_indices=sel))
        assert resp.status_code == 200
        data = resp.json()
        assert data["fit_indices"] == sel
        assert data["pairs"] == old["pairs"] == [[i, i] for i in range(24)]
        assert data["n_aligned"] == len(data["pair_dist"]) == 24
        assert data["n_close_5A"] == (9 if len(sel) == 9 else old["n_close_5A"])
        assert data["tm_score_norm_min"] == data["tm_score_norm_b"]
        if len(sel) == 24:
            assert data["pair_dist"] == old["pair_dist"]
        else:
            assert data["pair_dist"][:9] == [0.] * 9
            assert 0.375 < data["tm_score_norm_min"] < 0.38


@pytest.mark.parametrize("sel", [
    None, "all", [], list(range(7)), [-1] + list(range(7)),
    list(range(7)) + [24], list(range(7)) + [6], list(range(7)) + [7.0],
    list(range(7)) + [True], list(reversed(range(9))), list(range(25))
])
def test_invalid_selection(chains, sel):
    client, query = chains
    assert client.post("/api/superpose/A/B", json=dict(query, fit_indices=sel)).status_code == 422


def test_degenerate_selection(chains, monkeypatch):
    client, query = chains
    original = server.load_chain

    def degenerate(acc):
        data = original(acc)
        data["ca"][:9] = 0
        return data

    monkeypatch.setattr(server, "load_chain", degenerate)
    result = client.post("/api/superpose/A/B", json=dict(query, fit_indices=list(range(9))))
    assert result.status_code == 422
    assert "Degenerate" in result.json()["detail"]


def test_cache_separates_subsets_and_default(chains, monkeypatch):
    client, query = chains
    monkeypatch.setattr(server, "STATE", type("State", (), {"content_sig": "region-test"})())
    monkeypatch.setattr(server, "_superpose_fixed_cache", server._CachedJsonResponse(max_bytes=1 << 20))
    builds = []
    compute = server._compute_superpose_fixed

    def count_builds(*args):
        builds.append(args[-1])
        return compute(*args)

    monkeypatch.setattr(server, "_compute_superpose_fixed", count_builds)
    first, second = list(range(9)), list(range(9, 18))
    for subset in (first, second, None, first, None, second):
        payload = query if subset is None else dict(query, fit_indices=subset)
        response = client.post("/api/superpose/A/B", json=payload)
        assert response.status_code == 200
        assert response.json().get("fit_indices") == subset
    assert builds == [first, second, None]


def test_indices_count_only_paired_residues(chains):
    client, query = chains
    query["target_index"][0] = -1
    selected = list(range(8))
    response = client.post("/api/superpose/A/B", json=dict(query, fit_indices=selected))
    assert response.status_code == 200
    data = response.json()
    assert data["pairs"][0] == [1, 1]
    assert data["pair_dist"][:8] == [0.] * 8
    invalid = dict(query, fit_indices=selected + [23])
    assert client.post("/api/superpose/A/B", json=invalid).status_code == 422
