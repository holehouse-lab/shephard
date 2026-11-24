"""
SHEPHARD regression suite : explicit tests for every bug fixed for the 0.2.5
release.

Each test is named after the bug it guards and fails if the underlying bug is
ever reintroduced. The defensive file-input changes made in the same release
are covered separately in test_file_input_robustness.py. Bugs fixed in
earlier releases are covered in test_bugfix_regressions.py,
test_bugfix_regressions_0_2_3.py and test_bugfix_regressions_0_2_4.py.

Holehouse Lab - Washington University in St. Louis
"""

import io
import os
import subprocess
import sys
import urllib.error
import urllib.request

import numpy as np
import pytest

import shephard
from shephard.proteome import Proteome
from shephard.exceptions import (ShephardException, SiteException,
                                 ProteinException, ProteomeException,
                                 TrackException, DomainException,
                                 APIException, UtilitiesException)
from shephard.interfaces import si_sites, si_domains, si_tracks
from shephard.apis import fasta, uniprot, metapredict_api
from shephard.tools import (domain_tools, site_tools, sequence_tools,
                            attribute_tools, track_tools, experimental)

SEQ = 'ACDEFGHIKLMNPQRSTVWY'


def _proteome(n=2, seq=SEQ):
    return Proteome([{'sequence': seq, 'name': f'p{i}', 'unique_ID': f'U{i}',
                      'attributes': {}} for i in range(n)])


# ===========================================================================
# proteome.py / protein.py book-keeping
# ===========================================================================
def test_remove_protein_forgets_its_annotations():
    P = _proteome()
    p = P.protein('U0')
    p.add_domain(1, 5, 'dom')
    p.add_site(3, 'phos')
    p.add_track('t', values=[0]*len(SEQ))

    P.remove_protein('U0')

    assert P.unique_domain_types == []
    assert P.unique_site_types == []
    assert P.unique_track_names == []

    # ... so the track name is free to be reused with a different type
    P.protein('U1').add_track('t', symbols='A'*len(SEQ))
    assert P.track_names_to_track_type == {'t': 'symbols'}


def test_force_overwrite_forgets_replaced_protein():
    P = Proteome([{'sequence': 'ACDEFGHIKL', 'name': 'p', 'unique_ID': 'U0'}])
    P.protein('U0').add_domain(1, 5, 'dom')

    # re-adding a copy of itself must not double-count the domain
    P.add_proteins([P.protein('U0')], force_overwrite=True)
    assert P._unique_domain_types == {'dom': 1}

    # and replacing it with a fresh protein must forget it entirely
    P.add_protein('AAAAA', 'x', 'U0', force_overwrite=True)
    assert P.unique_domain_types == []


def test_proteome_constructor_honours_force_overwrite():
    P = Proteome([{'sequence': 'AAAA', 'name': 'a', 'unique_ID': 'X'},
                  {'sequence': 'CCCC', 'name': 'b', 'unique_ID': 'X'}],
                 force_overwrite=True)
    assert len(P) == 1
    assert P.protein('X').sequence == 'CCCC'


def test_add_proteins_is_atomic_on_duplicates():
    P = Proteome([{'sequence': 'AAAA', 'name': 'a', 'unique_ID': 'x2'}])

    with pytest.raises(ProteomeException):
        P.add_proteins([{'sequence': 'MKKK', 'name': 'n', 'unique_ID': 'x1'},
                        {'sequence': 'MKKK', 'name': 'n', 'unique_ID': 'x2'}])

    # x1 must not have been added before x2 raised
    assert P.proteins == ['x2']


def test_protein_dictionary_attributes_key_is_optional():
    P = Proteome([{'sequence': 'AAAA', 'name': 'a', 'unique_ID': 'x'}])
    assert P.protein('x').attributes == []


def test_copy_protein_with_autonamed_duplicate_domains():
    P = _proteome()
    P.protein('U0').add_domain(1, 5, 'dom')
    P.protein('U0').add_domain(1, 5, 'dom', autoname=True)

    Q = Proteome([P.protein('U0')])
    assert Q.protein('U0').domain_names == ['dom_1_5', 'dom_1_5_1']
    assert Q._unique_domain_types == {'dom': 2}


def test_failed_protein_copy_does_not_leak_book_keeping():
    P = _proteome()
    P.protein('U0').add_domain(1, 5, 'dom')
    P.protein('U0').add_track('t', values=[0]*len(SEQ))

    # 't' is a symbols track in the destination, so the copy must fail...
    Q = _proteome(1)
    Q.add_protein(SEQ, 'other', 'other')
    Q.protein('other').add_track('t', symbols='A'*len(SEQ))
    Q.remove_protein('U0')

    with pytest.raises(ProteomeException):
        Q.add_proteins([P.protein('U0')])

    # ... without leaving the half-copied protein's domain type behind
    assert Q.unique_domain_types == []
    assert Q._unique_track_names == {'t': 1}


def test_add_proteins_rejects_non_list_input():
    with pytest.raises(ProteomeException):
        Proteome().add_proteins({'sequence': 'AAA', 'name': 'a', 'unique_ID': 'x'})

    with pytest.raises(ProteomeException):
        Proteome().add_proteins(['a', 'b'])


def test_remove_proteins_rejects_a_bare_string():
    F = Proteome([{'sequence': 'AAAA', 'name': str(i), 'unique_ID': str(i)} for i in range(3)])

    # previously this silently removed proteins '1' and '2'
    with pytest.raises(ProteomeException):
        F.remove_proteins('12', safe=False)
    assert len(F) == 3


def test_integer_unique_IDs_are_cast_consistently():
    F = Proteome([{'sequence': 'AAAA', 'name': 'a', 'unique_ID': '0'}])
    assert F.check_unique_ID(0)
    assert 0 in F
    assert np.str_('0') in F


def test_proteome_indexing_with_numpy_integers():
    P = _proteome(3)
    assert P[np.int64(0)].unique_ID == 'U0'
    assert P[np.int64(-1)].unique_ID == 'U2'


def test_attribute_dictionaries_are_not_shared():
    shared = {}
    P = Proteome([{'sequence': 'AAAA', 'name': 'a', 'unique_ID': 'A', 'attributes': shared},
                  {'sequence': 'CCCC', 'name': 'c', 'unique_ID': 'C', 'attributes': shared}])
    P.protein('A').add_attribute('k', 1)

    assert P.protein('C').attributes == []
    assert shared == {}

    # the same is true of Domains, Sites and Tracks
    common = {'src': 'me'}
    p = P.protein('A')
    p.add_domain(1, 2, 'x', attributes=common)
    p.add_site(3, 'y', attributes=common)
    p.domains[0].add_attribute('score', 1.0)
    assert p.site(3)[0].attributes == ['src']
    assert common == {'src': 'me'}


# ===========================================================================
# protein.py : domains, sites, tracks
# ===========================================================================
def test_overlap_mode_includes_domain_start_residue():
    P = _proteome()
    p = P.protein('U0')
    p.add_domain(10, 15, 'dom')

    # a range whose last residue is the domain's first residue overlaps it
    assert len(p.get_domains_by_range(5, 10, mode='overlap')) == 1
    assert len(p.get_domains_by_position(8, wiggle=2)) == 1
    assert len(p.get_domains_by_position_and_type(8, 'dom', wiggle=2)) == 1

    # and just short of it does not
    assert len(p.get_domains_by_range(5, 9, mode='overlap')) == 0


def test_site_lists_are_copies():
    P = _proteome()
    p = P.protein('U0')
    for t in 'abcd':
        p.add_site(5, t)

    # iterating and removing previously skipped every other Site
    for s in p.site(5):
        p.remove_site(s)

    assert p.sites == []
    assert P.unique_site_types == []

    # mutating a returned list must not affect the protein
    p.add_site(6, 'x')
    p.site(6).clear()
    p.get_sites_by_range(1, 10)[6].clear()
    assert len(p.site(6)) == 1


def test_track_type_can_change_when_only_holder():
    P = _proteome()
    p = P.protein('U0')
    p.add_track('t', values=[0]*len(SEQ))
    p.add_track('t', symbols='A'*len(SEQ), safe=False)

    assert p.track('t').track_type == 'symbols'
    assert P._unique_track_names == {'t': 1}


def test_rejected_track_is_not_counted():
    P = _proteome()
    P.protein('U0').add_track('t', values=[0]*len(SEQ))

    with pytest.raises(ProteomeException):
        P.protein('U1').add_track('t', symbols='A'*len(SEQ))

    P.protein('U0').remove_track(P.protein('U0').track('t'))
    assert P.unique_track_names == []


def test_si_tracks_safe_false_skips_type_clash():
    P = _proteome()
    P.protein('U0').add_track('t', values=[0]*len(SEQ))

    # previously the ProteomeException escaped even with safe=False
    si_tracks.add_tracks_from_dictionary(P, {'U1': [{'track_name': 't', 'track_data': 'A'*len(SEQ)}]},
                                         'symbols', safe=False, verbose=False)
    assert P.protein('U1').track('t', safe=False) is None


def test_remove_uses_identity_not_name():
    P = _proteome()
    P.protein('U0').add_domain(1, 5, 'dom')
    P.protein('U1').add_domain(1, 5, 'dom')

    with pytest.raises(ProteinException):
        P.protein('U0').remove_domain(P.protein('U1').domain('dom_1_5'))
    assert len(P.protein('U0').domains) == 1

    P.protein('U0').add_track('t', values=[0]*len(SEQ))
    P.protein('U1').add_track('t', values=[0]*len(SEQ))

    # a Track from another protein is ignored with safe=False (previously it
    # raised regardless)
    P.protein('U0').remove_track(P.protein('U1').track('t'), safe=False)
    assert P.protein('U0').track('t') is not None


def test_get_track_values_safe_false_on_symbols_track():
    P = _proteome()
    p = P.protein('U0')
    p.add_track('s', symbols='A'*len(SEQ))

    assert p.get_track_values('s', safe=False) is None
    with pytest.raises(ProteinException):
        p.get_track_values('s')


@pytest.mark.parametrize('bad', [float('nan'), 2.5, None, 'abc', [1], True])
def test_invalid_positions_raise_shephard_exceptions(bad):
    P = _proteome()
    p = P.protein('U0')
    p.add_track('t', values=[0]*len(SEQ))

    calls = [lambda: p.residue(bad),
             lambda: p.add_site(bad, 'x'),
             lambda: p.add_domain(bad, 5, 'x'),
             lambda: p.site(bad),
             lambda: p.get_sequence_context(bad),
             lambda: p.get_sites_by_range(bad, 5),
             lambda: p.get_domains_by_range(bad, 5),
             lambda: p.track('t').value(bad)]

    # note start=None is valid here (it means 'from the first residue')
    if bad is not None:
        calls.append(lambda: p.get_track_values('t', start=bad))

    for call in calls:
        with pytest.raises(ShephardException):
            call()


def test_integer_like_positions_are_accepted():
    P = _proteome()
    p = P.protein('U0')
    p.add_track('t', values=list(range(len(SEQ))))

    assert p.residue(np.int64(3)) == 'D'
    assert p.residue(3.0) == 'D'
    assert p.residue('3') == 'D'
    assert p.track('t').values_region(np.float64(2.0), 5.0) == [1.0, 2.0, 3.0, 4.0]


def test_reversed_ranges_raise():
    P = _proteome()
    p = P.protein('U0')
    p.add_track('t', values=[0]*len(SEQ))

    for call in [lambda: p.get_sequence_region(5, 3),
                 lambda: p.get_sites_by_range(5, 3),
                 lambda: p.get_domains_by_range(12, 5, mode='internal'),
                 lambda: p.get_track_values('t', 10, 5)]:
        with pytest.raises(ProteinException):
            call()

    with pytest.raises(TrackException):
        p.track('t').values_region(10, 5)


def test_negative_offset_and_wiggle_raise():
    P = _proteome()
    p = P.protein('U0')
    p.add_site(10, 'x')

    with pytest.raises(ProteinException):
        p.get_sequence_context(10, offset=-2)

    with pytest.raises(ProteinException):
        p.get_sites_by_range(1, 3, wiggle=0.5)

    with pytest.raises(ShephardException):
        p.site(10)[0].get_track_values('t', offset=-1)


def test_track_error_message_names_offending_position():
    P = _proteome()
    t_ = P.protein('U0')
    t_.add_track('t', values=[0]*len(SEQ))

    with pytest.raises(ProteinException) as excinfo:
        t_.track('t').values_region(1, 50)
    assert '[50]' in str(excinfo.value)


def test_add_domains_on_removed_protein_adds_to_that_protein():
    P = _proteome()
    p = P.protein('U0')
    P.remove_protein('U0')
    P.add_protein(SEQ, 'new', 'U0')

    # previously this looked the protein up by unique_ID, so it annotated the
    # replacement protein rather than p
    p.add_domains([{'start': 1, 'end': 5, 'domain_type': 'x'}])
    assert len(p.domains) == 1
    assert len(P.protein('U0').domains) == 0


def test_add_domain_bad_start_is_caught_with_safe_false():
    P = _proteome()
    si_domains.add_domains_from_dictionary(P, {'U0': [{'start': 'abc', 'end': 5, 'domain_type': 'x'}]},
                                           safe=False, verbose=False)
    assert P.protein('U0').domains == []


def test_empty_types_rejected():
    P = _proteome()
    p = P.protein('U0')
    with pytest.raises(ProteinException):
        p.add_domain(1, 5, None)
    with pytest.raises(ProteinException):
        p.add_site(3, '')


def test_build_track_accepts_values_only_dictionary():
    P = _proteome()
    p = P.protein('U0')
    p.build_track('t', None, lambda x: {'values': [1]*len(SEQ)})
    assert p.track('t').track_type == 'values'

    with pytest.raises(ProteinException):
        p.build_track('u', None, lambda x: [1]*len(SEQ))


def test_convert_to_valid_copy_does_not_raise_on_length_change():
    P = Proteome([{'sequence': 'AAX*', 'name': 'a', 'unique_ID': 'A'}])
    assert P.protein('A').convert_to_valid(copy=True) == 'AAG'
    assert P.protein('A').sequence == 'AAX*'


def test_get_sites_by_type_is_sorted_and_deduplicated():
    P = _proteome()
    p = P.protein('U0')
    p.add_site(10, 'phos')
    p.add_site(3, 'phos')

    sites = p.get_sites_by_type(['phos', 'phos'], return_list=True)
    assert [s.position for s in sites] == [3, 10]
    assert len(p.get_sites_by_type(np.str_('phos'), return_list=True)) == 2


# ===========================================================================
# domain.py / site.py / track.py
# ===========================================================================
def test_update_domain_name_rekeys_protein():
    P = _proteome()
    p = P.protein('U0')
    p.add_domain(3, 10, 'IDR')
    d = p.domains[0]
    d.update_domain_name('renamed')

    assert p.domain('renamed') is d
    p.remove_domain(d)
    assert P.unique_domain_types == []


def test_update_domain_name_rejects_existing_name():
    P = _proteome()
    p = P.protein('U0')
    p.add_domain(1, 5, 'a')
    p.add_domain(6, 10, 'b')

    with pytest.raises(DomainException):
        p.domain('a_1_5').update_domain_name('b_6_10')


def test_failed_add_site_leaves_no_empty_entry():
    P = _proteome()
    p = P.protein('U0')

    with pytest.raises(SiteException):
        p.add_site(5, 'phos', value='abc')

    assert p.site_positions == []
    assert p.site(5, safe=False) == []


def test_bad_site_value_skipped_with_safe_false():
    P = _proteome()
    si_sites.add_sites_from_dictionary(P, {'U0': [{'position': 5, 'site_type': 'x',
                                                   'symbol': None, 'value': 'abc'}]},
                                       safe=False)
    assert P.protein('U0').sites == []

    P.protein('U0').add_site(5, 'x', value=1.0)
    with pytest.raises(SiteException):
        P.protein('U0').site(5)[0].update_site_value('abc')


@pytest.mark.parametrize('kwargs', [{'values': [1.0]*19 + [None]},
                                    {'values': 5},
                                    {'values': 'A'*20},
                                    {'symbols': 5}])
def test_bad_track_input_raises_track_exception(kwargs):
    P = _proteome()
    with pytest.raises(TrackException):
        P.protein('U0').add_track('t', **kwargs)


def test_track_accepts_tuples_arrays_and_generators():
    P = _proteome()
    p = P.protein('U0')
    p.add_track('a', symbols=tuple('A'*len(SEQ)))
    p.add_track('b', symbols=np.array(list('A'*len(SEQ))))
    p.add_track('c', values=(i for i in range(len(SEQ))))

    assert p.track('a').symbols[:2] == ['A', 'A']
    assert p.track('c').values[:3] == [0.0, 1.0, 2.0]


# ===========================================================================
# apis/fasta.py
# ===========================================================================
def test_fasta_round_trip_with_pipe_in_unique_ID(tmp_path):
    P = fasta.fasta_to_proteome(shephard.get_data('test_data/testset_1.fasta'), use_header_as_unique_ID=True)

    fn = str(tmp_path / 'x.fasta')
    fasta.proteome_to_fasta(fn, P)
    P2 = fasta.shephard_fasta_to_proteome(fn)

    assert P2.proteins == P.proteins


def test_fasta_special_characters_do_not_corrupt_file(tmp_path):
    P = Proteome([{'sequence': 'MKKK', 'name': 'p\nEEE', 'unique_ID': 'a|b%7C\tc',
                   'attributes': {'note': 'first\nACDEF', 'a=b': 'c=d'}}])

    fn = str(tmp_path / 'y.fasta')
    fasta.proteome_to_fasta(fn, P, include_attributes_in_header=True)
    q = fasta.shephard_fasta_to_proteome(fn)[0]

    assert q.unique_ID == 'a|b%7C\tc'
    assert q.sequence == 'MKKK'
    assert q.name == 'p EEE'
    assert q.attribute('note') == 'first ACDEF'
    assert q.attribute('a-b') == 'c=d'


def test_fasta_errors_are_api_exceptions(tmp_path):
    with pytest.raises(APIException):
        fasta.fasta_to_proteome(str(tmp_path / 'missing.fasta'))

    fn = str(tmp_path / 'dup.fasta')
    with open(fn, 'w') as fh:
        fh.write('>a\nMKKK\n>a\nMEEE\n')

    # a protfasta error was previously not a ShephardException at all
    with pytest.raises(APIException):
        fasta.fasta_to_proteome(fn)


def test_fasta_force_overwrite_without_existing_proteome(tmp_path):
    fn = str(tmp_path / 'd.fasta')
    with open(fn, 'w') as fh:
        fh.write('>sp|P1|A one\nMKKK\n>sp|P1|A two\nMEEE\n')

    P = fasta.fasta_to_proteome(fn, build_unique_ID=lambda h: h.split('|')[1], force_overwrite=True)
    assert len(P) == 1


def test_fasta_build_unique_ID_failure_names_header(tmp_path):
    fn = str(tmp_path / 'd.fasta')
    with open(fn, 'w') as fh:
        fh.write('>not_a_uniprot_header\nMKKK\n')

    with pytest.raises(APIException) as excinfo:
        fasta.fasta_to_proteome(fn, build_unique_ID=lambda h: h.split('|')[1])
    assert 'not_a_uniprot_header' in str(excinfo.value)


def test_fasta_is_atomic_when_adding_to_existing_proteome(tmp_path):
    P = Proteome([{'sequence': 'MKKK', 'name': 'a', 'unique_ID': 'x2'}])

    fn = str(tmp_path / 'f.fasta')
    with open(fn, 'w') as fh:
        fh.write('>x1\nMKKK\n>x2\nMEEE\n')

    with pytest.raises(ProteomeException):
        fasta.fasta_to_proteome(fn, proteome=P, use_header_as_unique_ID=True)

    assert P.proteins == ['x2']


def test_shephard_fasta_rejects_malformed_attribute(tmp_path):
    fn = str(tmp_path / 's.fasta')
    with open(fn, 'w') as fh:
        fh.write('>SHPRD|u1|name SHPRD_ATTRIBUTES=\tno_equals_sign\nMKKK\n')

    with pytest.raises(APIException):
        fasta.shephard_fasta_to_proteome(fn)


# ===========================================================================
# apis/metapredict_api.py, apis/albatross_api.py, package imports
# ===========================================================================
def test_importing_apis_does_not_import_predictors():
    # importing metapredict (and so PyTorch) takes seconds, so importing
    # shephard.apis (e.g. just to read a FASTA file) must not do it
    code = 'import sys, shephard.apis; print("metapredict" in sys.modules, "sparrow" in sys.modules)'
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == 'False False'


def test_package_imports_expose_all_modules():
    from shephard import apis, tools
    assert hasattr(apis, 'albatross_api')
    assert hasattr(tools, 'attribute_tools')
    assert hasattr(tools, 'experimental')


class _FakeDisorder:
    def __init__(self, n):
        self.disordered_domain_boundaries = [[0, 5]]
        self.folded_domain_boundaries = []
        self.disorder = [0.5]*n


class _FakeMeta:
    @staticmethod
    def predict_disorder(uid2seq, **kwargs):
        if kwargs.get('return_domains'):
            return {k: _FakeDisorder(len(v)) for k, v in uid2seq.items()}
        return {k: [None, [0.5]*len(v)] for k, v in uid2seq.items()}


def test_metapredict_clash_raises_before_anything_is_added(monkeypatch):
    monkeypatch.setattr(metapredict_api, 'meta', _FakeMeta)
    monkeypatch.setattr(metapredict_api, '_check_metapredict', lambda: None)

    P = _proteome(3)
    P.protein('U2').add_track('disorder', values=[0]*len(SEQ))

    with pytest.raises(ProteinException):
        metapredict_api.annotate_proteome_with_disorder_tracks_and_disordered_domains(P, show_progress_bar=False)

    # previously U0 and U1 had already been annotated when U2 raised
    assert P.domains == []
    assert P.protein('U0').track('disorder', safe=False) is None


def test_metapredict_empty_proteome_is_a_no_op(monkeypatch):
    monkeypatch.setattr(metapredict_api, 'meta', _FakeMeta)
    monkeypatch.setattr(metapredict_api, '_check_metapredict', lambda: None)
    metapredict_api.annotate_proteome_with_disorder_track(Proteome(), show_progress_bar=False)


def test_metapredict_errors_are_api_exceptions(monkeypatch):
    class _Broken:
        @staticmethod
        def predict_disorder(uid2seq, **kwargs):
            raise ValueError('invalid residue')

    monkeypatch.setattr(metapredict_api, 'meta', _Broken)
    monkeypatch.setattr(metapredict_api, '_check_metapredict', lambda: None)

    with pytest.raises(APIException):
        metapredict_api.annotate_proteome_with_disorder_track(_proteome(), show_progress_bar=False)


# ===========================================================================
# apis/uniprot.py
# ===========================================================================
from shephard.tests.test_api_uniprot_annotation import (_feature, _record, FakeAPI,
                                                         FakeResponse, _http_error)

USEQ = 'ACDEFGHIKLMNPQRSTVWY' * 3


def _uproteome(accessions=('P04637',)):
    return Proteome([{'sequence': USEQ, 'name': a, 'unique_ID': a} for a in accessions])


def test_uniprot_safe_true_is_atomic_across_proteome(monkeypatch):
    monkeypatch.setattr(uniprot, '_http_get_json',
                        FakeAPI([_record('O00401', [_feature('Domain', 1, 10), _feature('Modified residue', 5, 5)], sequence=USEQ),
                                 _record('Q9UJX3', sequence='M'*50)]))
    P = _uproteome(['O00401', 'Q9UJX3'])

    with pytest.raises(APIException):
        uniprot.annotate_proteome_with_uniprot(P, secondary_structure_track=True)

    # nothing was added to the protein that would have succeeded...
    assert P.protein('O00401').domains == []
    assert P.protein('O00401').sites == []
    assert P.unique_track_names == []

    # ... so re-running with safe=False (as the docs suggest) cannot duplicate
    uniprot.annotate_proteome_with_uniprot(P, secondary_structure_track=True, safe=False, verbose=False)
    assert [d.domain_name for d in P.protein('O00401').domains] == ['uniprot_domain_1_10']


def test_uniprot_safe_true_is_atomic_within_protein(monkeypatch):
    unusable = {'type': 'Region', 'location': {'start': {'value': None}, 'end': {'value': 5}}}
    monkeypatch.setattr(uniprot, '_http_get_json',
                        FakeAPI([_record(features=[_feature('Domain', 1, 10), unusable], sequence=USEQ)]))
    P = _uproteome()

    with pytest.raises(APIException):
        uniprot.annotate_protein_with_uniprot(P.protein('P04637'))
    assert P.protein('P04637').domains == []


def test_uniprot_safe_false_skips_rather_than_overwrites(monkeypatch):
    monkeypatch.setattr(uniprot, '_http_get_json',
                        FakeAPI([_record(features=[_feature('Region', 1, 30, description='A'),
                                                   _feature('Region', 1, 30, description='B')], sequence=USEQ)]))
    P = _uproteome()
    p = P.protein('P04637')

    summary = uniprot.annotate_protein_with_uniprot(p, safe=False, autoname=False, verbose=False)

    assert summary['domains'] == 1
    assert summary['skipped'] == 1
    assert [d.attribute('description') for d in p.domains] == ['A']


def test_uniprot_failed_batch_does_not_discard_others(monkeypatch):
    api = FakeAPI([_record(a, features=[_feature('Domain', 1, 10)], sequence=USEQ)
                   for a in ['P04637', 'P38398', 'Q9UJX3', 'O95905']])
    calls = {'n': 0}

    def flaky(url, timeout=30, n_retries=3):
        calls['n'] = calls['n'] + 1
        if calls['n'] == 2:
            raise APIException('boom')
        return api(url)

    monkeypatch.setattr(uniprot, '_http_get_json', flaky)
    P = _uproteome(['P04637', 'P38398', 'Q9UJX3', 'O95905'])

    summary = uniprot.annotate_proteome_with_uniprot(P, chunk_size=2, safe=False, verbose=False)

    assert summary['P04637']['domains'] == 1
    assert summary['P38398']['domains'] == 1
    assert summary['Q9UJX3']['error'] == 'request failed'
    assert summary['O95905']['error'] == 'request failed'


@pytest.mark.parametrize('error', [TimeoutError('timed out'), ConnectionResetError('reset')])
def test_uniprot_timeouts_are_retried_and_wrapped(monkeypatch, error):
    attempts = {'n': 0}

    def _urlopen(request, timeout=None):
        attempts['n'] = attempts['n'] + 1
        raise error

    monkeypatch.setattr(urllib.request, 'urlopen', _urlopen)

    with pytest.raises(APIException):
        uniprot._http_get_json('http://example.com', n_retries=2, _sleep=lambda s: None)

    assert attempts['n'] == 3


def test_uniprot_error_body_that_is_not_an_object(monkeypatch):
    def _urlopen(request, timeout=None):
        raise _http_error(400, body=b'["bad"]')

    monkeypatch.setattr(urllib.request, 'urlopen', _urlopen)

    with pytest.raises(APIException):
        uniprot._http_get_json('http://example.com')


def test_uniprot_bad_utf8_body(monkeypatch):
    monkeypatch.setattr(urllib.request, 'urlopen', lambda request, timeout=None: FakeResponse(b'\xff\xfe\x00'))
    with pytest.raises(APIException):
        uniprot._http_get_json('http://example.com')


@pytest.mark.parametrize('value,expected', [('-5', 0.0), ('nan', 1.0), ('inf', 1.0),
                                            ('86400', float(uniprot.MAX_RETRY_DELAY))])
def test_uniprot_retry_after_is_sanitised(value, expected):
    error = _http_error(429, headers={'Retry-After': value})
    assert uniprot._retry_delay(error, 1) == expected


def test_uniprot_null_json_fields(monkeypatch):
    monkeypatch.setattr(uniprot, '_http_get_json', lambda url, timeout=30, n_retries=3: {'results': None})
    assert uniprot._fetch_uniprot_records(['P04637'], ['accession']) == {}

    record = {'primaryAccession': 'P04637', 'features': None, 'uniProtKBCrossReferences': None,
              'secondaryAccessions': None, 'sequence': {'value': USEQ}}
    monkeypatch.setattr(uniprot, '_http_get_json', lambda url, timeout=30, n_retries=3: {'results': [record]})

    P = _uproteome()
    summary = uniprot.annotate_protein_with_uniprot(P.protein('P04637'), experimental_structures=True)
    assert summary['domains'] == 0


def test_uniprot_missing_sequence_is_not_a_pass(monkeypatch):
    monkeypatch.setattr(uniprot, '_http_get_json',
                        lambda url, timeout=30, n_retries=3: {'results': [{'primaryAccession': 'P04637'}]})
    P = _uproteome()
    summary = uniprot.annotate_protein_with_uniprot(P.protein('P04637'), safe=False, verbose=False)
    assert summary['error'] == 'no sequence returned'


def test_uniprot_ligand_and_substitution_attributes():
    f = _feature('Binding site', 5, 5)
    f['ligand'] = {'name': 'ATP', 'id': 'ChEBI:CHEBI:30616'}
    attributes = uniprot._feature_attributes(f, 'P1')
    assert attributes['ligand'] == 'ATP'
    assert attributes['ligand_id'] == 'ChEBI:CHEBI:30616'

    g = _feature('Natural variant', 6, 6)
    g['alternativeSequence'] = {'originalSequence': 'Q', 'alternativeSequences': ['H']}
    g['location']['start']['modifier'] = 'UNSURE'
    attributes = uniprot._feature_attributes(g, 'P1')
    assert attributes['original_sequence'] == 'Q'
    assert attributes['alternative_sequence'] == 'H'
    assert attributes['start_modifier'] == 'UNSURE'

    # a JSON null must not become the string 'None'
    attributes = uniprot._feature_attributes({'type': 'Domain', 'description': None}, 'P1')
    assert attributes['description'] == ''


def test_uniprot_evidence_round_trips_through_domains_file(tmp_path, monkeypatch):
    evidence = [{'evidenceCode': 'ECO:0000269', 'source': 'PubMed', 'id': '25732823'}]
    monkeypatch.setattr(uniprot, '_http_get_json',
                        FakeAPI([_record(features=[_feature('Domain', 1, 10, evidences=evidence)], sequence=USEQ)]))
    P = _uproteome()
    uniprot.annotate_protein_with_uniprot(P.protein('P04637'))

    fn = str(tmp_path / 'd.tsv')
    si_domains.write_domains(P, fn)

    P2 = _uproteome()
    si_domains.add_domains_from_file(P2, fn)

    # colons in attribute values used to be written as '-'
    assert P2.domains[0].attribute('evidence') == 'ECO:0000269|PubMed:25732823'


def test_uniprot_empty_accession_in_header():
    with pytest.raises(UtilitiesException):
        uniprot.uniprot_accession_from_line('sp||NAME')


# ===========================================================================
# tools
# ===========================================================================
def _domains_from_bits(bits, gap, minsize):
    P = Proteome([{'sequence': 'A'*len(bits), 'name': 'x', 'unique_ID': 'x'}])
    P.protein('x').add_track('t', values=bits)
    d = domain_tools.build_domains_from_track_values(P, 't', lambda v: [int(i) for i in v], 'D',
                                                     gap_closure=gap, minimum_region_size=minsize,
                                                     verbose=False)
    return [(x['start'], x['end']) for x in d.get('x', [])]


def test_build_domains_keeps_regions_of_exactly_minimum_size():
    assert _domains_from_bits([0]*10 + [1]*20 + [0]*10, 0, 20) == [(11, 30)]
    assert _domains_from_bits([0]*10 + [1]*19 + [0]*10, 0, 20) == []


def test_build_domains_closes_gaps_at_the_c_terminus():
    assert _domains_from_bits([0]*20 + [1]*30 + [0] + [1], 1, 5) == [(21, 52)]
    assert _domains_from_bits([1] + [0] + [1]*30 + [0]*20, 1, 5) == [(1, 32)]


def test_build_domains_removes_every_short_region():
    assert _domains_from_bits([0] + [1, 0]*10, 0, 2) == []


def test_build_domains_rejects_symbols_track_and_bad_parameters():
    P = Proteome([{'sequence': SEQ, 'name': 'x', 'unique_ID': 'x'}])
    P.protein('x').add_track('s', symbols='A'*len(SEQ))

    with pytest.raises(DomainException):
        domain_tools.build_domains_from_track_values(P, 's', lambda v: v, 'D', verbose=False)

    with pytest.raises(DomainException):
        domain_tools.build_domains_from_track_values(P, 's', lambda v: v, 'D', gap_closure=-1, verbose=False)


@pytest.mark.parametrize('window_size', [0, -5, 2.5])
def test_site_density_rejects_bad_window(window_size):
    P = _proteome()
    with pytest.raises(ShephardException):
        site_tools.build_site_density_vector(P.protein('U0'), window_size=window_size)


def test_find_string_positions_rejects_empty_and_invalid_queries():
    with pytest.raises(ShephardException):
        sequence_tools.find_string_positions('', 'ACD')
    with pytest.raises(ShephardException):
        sequence_tools.find_string_positions('[', 'ACD')


def test_cast_attributes_accepts_single_key():
    P = _proteome()
    p = P.protein('U0')
    p.add_attribute('rg', '1.5')
    p.add_attribute('other', '2.5')

    attribute_tools.cast_attributes(p, include='rg')
    assert p.attribute('rg') == 1.5
    assert p.attribute('other') == '2.5'


def test_build_track_from_domains_accepts_list_of_types():
    P = _proteome()
    P.protein('U0').add_domain(1, 3, 'a')
    P.protein('U0').add_domain(5, 6, 'b')

    tracks = track_tools.build_track_from_domains(P, domain_type=['a', 'b'])
    assert ''.join(tracks['U0'][:7]) == '1110110'


def test_experimental_rejects_zero_sample_size():
    P = _proteome()
    P.protein('U0').add_domain(1, 5, 'a')
    with pytest.raises(UtilitiesException):
        experimental.get_site_density_in_domain_normalized_by_protein(P.protein('U0').domains[0], 'x', sample_size=0)
