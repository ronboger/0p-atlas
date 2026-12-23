from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phylo_store import PhyloStore, _Profile


def profile(pfam='', pgap='', rep='REP'):
    row = dict(profile_idx=0, n_members=10, msa_width=4, n_human=0,
               dark_frac=0.5, mean_cc=0, superkingdom_counts='{}',
               rep_accession=rep, novelty_tier='', pfam39_top_name=pfam,
               pfam39_top_acc='PF1' if pfam else '', pfam39_evalue=0,
               pgap13_top_name=pgap, pgap13_top_acc='PG1' if pgap else '',
               pgap13_evalue=0)
    return _Profile.from_row(row)


def store(p):
    s = PhyloStore.__new__(PhyloStore)
    s._catalog = {'1': p}
    s._events = {}
    s._search_index = [('1', p.search_text)]
    s._atlas = SimpleNamespace(n_families=0, family_ids=[])
    return s


@pytest.mark.parametrize('pfam', ['DUF1234', 'RRXRR', 'HNH', 'TnpB_C'])
def test_annotation_prefers_pgap(pfam):
    assert profile(pfam, 'guided_IscB').annotation_name == 'guided IscB'
    assert profile(pfam, 'IS200_TnpB').annotation_name == 'IS200 TnpB'


def test_domain_containing_loses_to_specific_title():
    s = store(profile('Kinase domain-containing protein'))
    assert s._display_name('1', 'RNA-guided endonuclease IscB') == 'RNA-guided endonuclease IscB'


def test_annotation_preserves_specific_pfam_and_kinase():
    assert profile('RNA-guided endonuclease IscB', 'HNH').annotation_name == 'RNA-guided endonuclease IscB'
    assert profile('Pkinase').annotation_name == 'Protein kinase (Pkinase)'


@pytest.mark.parametrize('pfam', ['RRXRR', 'DUF1234'])
def test_representative_title_over_cryptic_annotation(pfam):
    s = store(profile(pfam))
    meta = SimpleNamespace(base=SimpleNamespace(lookup=lambda _: 7),
                           cached_meta=lambda ids: {7: {'title': 'RNA-guided endonuclease IscB'}})
    assert s.family_display_name('1', meta) == 'RNA-guided endonuclease IscB'


@pytest.mark.parametrize('title', ['HNH endonuclease', 'Uncharacterized protein'])
def test_generic_title_does_not_override_specific_annotation(title):
    s = store(profile('RNA-guided endonuclease IscB'))
    assert s._display_name('1', title) == 'RNA-guided endonuclease IscB'


@pytest.mark.parametrize(('name', 'query'), [('guided_IscB', 'IscB'), ('guided_IscB', 'guided iscb'), ('IS200_TnpB', 'TnpB')])
def test_search_annotation(name, query):
    s = store(profile('', name))
    assert s.search_families(query)[0]['family_id'] == '1'


def test_empty_fallback():
    assert store(profile())._display_name('1', 'Hypothetical protein') == 'Uncharacterized structural family #1'


def test_metadata_search_fallback():
    s = store(profile('HNH'))
    s._atlas.family_id_for_protein = lambda dom_id: '1'
    meta = SimpleNamespace(meta=SimpleNamespace(search=lambda *args, **kwargs: [{'dom_id': 7}]),
                           base=SimpleNamespace(lookup=lambda _: 7),
                           cached_meta=lambda ids: {7: {'title': 'RNA-guided endonuclease IscB', 'aliases': ['IscB']}})
    assert s.search_families('IscB', s=meta)[0]['display_name'] == 'RNA-guided endonuclease IscB'
