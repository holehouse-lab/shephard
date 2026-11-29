"""
SHEPHARD regression suite : explicit tests for the bugs found (and fixed) in
the second audit of the codebase carried out for the 0.2.5 release.

Each test is named after the bug it guards and fails if the underlying bug is
ever reintroduced. The bugs fixed in the first 0.2.5 audit are covered in
test_bugfix_regressions_0_2_5.py.

Holehouse Lab - Washington University in St. Louis
"""

import importlib
import inspect
import os
import pkgutil
from fractions import Fraction

import numpy as np
import pytest

import shephard
from shephard.proteome import Proteome
from shephard.exceptions import (ShephardException, ProteinException,
                                 ProteomeException, TrackException,
                                 DomainException, SiteException,
                                 InterfaceException, APIException, 
                                 UtilitiesException)
from shephard import general_utilities
from shephard.interfaces import (si_sites, si_domains, si_tracks, si_proteins,
                                 si_protein_attributes, interface_tools)
from shephard.apis import fasta, uniprot, metapredict_api, albatross_api
from shephard.tools import (domain_tools, site_tools, sequence_tools,
                            attribute_tools, experimental)

SEQ = 'ACDEFGHIKLMNPQRSTVWY'


def _proteome(n=2, seq=SEQ):
    return Proteome([{'sequence': seq, 'name': f'p{i}', 'unique_ID': f'U{i}',
                      'attributes': {}} for i in range(n)])


def _write(path, text):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(text)
    return str(path)


def _book_keeping(P):
    return (sorted(P.unique_domain_types), sorted(P.unique_site_types), dict(P.track_names_to_track_type))


# ===========================================================================
# proteome.py - Proteins that have left the Proteome
# ===========================================================================
def test_removed_protein_cannot_change_proteome_book_keeping():
    P = _proteome()
    removed = P.protein('U0')
    removed.add_domain(1, 5, 'IDR')
    P.protein('U1').add_domain(1, 5, 'IDR')
    stale_domain = removed.domain('IDR_1_5')

    P.remove_protein('U0')

    # adding to the removed Protein must not add types to the Proteome...
    removed.add_domain(6, 9, 'ghost_domain')
    removed.add_site(1, 'ghost_site')
    removed.add_track('ghost_track', values=[0]*len(SEQ))
    assert _book_keeping(P) == (['IDR'], [], {})

    # ...and removing from it must not remove a type a live Protein holds
    removed.remove_domain(stale_domain)
    assert P.unique_domain_types == ['IDR']
    P.protein('U1').remove_domain(P.protein('U1').domain('IDR_1_5'))
    assert P.unique_domain_types == []

    # the ghost track name is free to be used with the other type
    P.protein('U1').add_track('ghost_track', symbols='A'*len(SEQ))


def test_removed_protein_still_works_on_its_own():
    P = _proteome()
    removed = P.protein('U0')
    removed.add_domain(1, 5, 'IDR')
    P.remove_protein('U0')

    assert removed.proteome is not P
    assert removed.proteome.unique_domain_types == ['IDR']
    assert removed.proteome.protein('U0') is removed

    removed.add_domain(6, 9, 'folded')
    assert sorted(removed.proteome.unique_domain_types) == ['IDR', 'folded']


def test_overwritten_protein_cannot_change_proteome_book_keeping():
    P = _proteome(1)
    old = P.protein('U0')
    old.add_domain(1, 3, 'IDR')

    P.add_protein(SEQ, 'replacement', 'U0', force_overwrite=True)
    new = P.protein('U0')
    new.add_domain(1, 3, 'IDR')

    old.remove_domain(old.domain('IDR_1_3'))
    old.add_domain(4, 6, 'stale_type')

    assert P.unique_domain_types == ['IDR']
    P.remove_protein('U0')
    assert P.proteins == []


# ===========================================================================
# proteome.py - adding and removing proteins
# ===========================================================================
def test_add_proteins_with_protein_objects_is_atomic():
    A = _proteome(3)
    A.protein('U1').add_track('score', values=[1.0]*len(SEQ))
    A.protein('U0').add_domain(1, 5, 'IDR')

    B = Proteome([{'sequence': SEQ, 'name': 'b', 'unique_ID': 'b'}])
    B.protein('b').add_track('score', symbols='H'*len(SEQ))
    before = _book_keeping(B)

    # the second Protein cannot be copied (its 'score' track is the wrong
    # type for B), so NONE of the three should be added
    with pytest.raises(ProteomeException):
        B.add_proteins([A.protein('U0'), A.protein('U1'), A.protein('U2')])

    assert B.proteins == ['b']
    assert _book_keeping(B) == before


def test_add_proteins_uncopyable_attribute_raises_shephard_exception():
    C = _proteome(2)
    C.protein('U1').add_attribute('reader', (i for i in range(3)))

    D = Proteome()
    with pytest.raises(ProteomeException):
        D.add_proteins(list(C))
    assert D.proteins == []


def test_add_proteins_force_overwrite_can_change_track_type():
    A = _proteome(1)
    A.protein('U0').add_track('ss', symbols='H'*len(SEQ))

    B = _proteome(1)
    B.protein('U0').add_track('ss', values=[1.0]*len(SEQ))

    B.add_proteins([A.protein('U0')], force_overwrite=True)
    assert B.track_names_to_track_type == {'ss': 'symbols'}


def test_add_proteins_failed_force_overwrite_restores_book_keeping():
    A = _proteome(2)
    A.protein('U0').add_domain(1, 5, 'new_type')
    A.protein('U1').add_attribute('reader', (i for i in range(3)))

    B = _proteome(2)
    B.protein('U0').add_domain(1, 5, 'old_type')
    original = B.protein('U0')

    with pytest.raises(ProteomeException):
        B.add_proteins([A.protein('U0'), A.protein('U1')], force_overwrite=True)

    assert B.protein('U0') is original
    assert B.unique_domain_types == ['old_type']


def test_copied_protein_keeps_domain_names():
    A = _proteome(1)
    p = A.protein('U0')
    p.add_domain(1, 5, 'IDR')
    p.domain('IDR_1_5').update_domain_name('N_terminal_IDR')

    # an autonamed domain whose sibling has since been removed
    p.add_domain(6, 9, 'X')
    p.add_domain(6, 9, 'X', autoname=True)
    p.remove_domain(p.domain('X_6_9'))

    B = Proteome([p])
    assert B.protein('U0').domain_names == p.domain_names
    assert B.protein('U0').domain('N_terminal_IDR').domain_type == 'IDR'


def test_copying_protein_does_not_clone_source_proteome():
    A = _proteome(50)
    p0, p1 = A.protein('U0'), A.protein('U1')
    p0.add_attribute('partners', [p1])
    p0.add_attribute('notes', ['a', 'b'])

    sub = Proteome([p0, p1])
    copied = sub.protein('U0')

    # the attribute still points at the original partner Protein, rather
    # than at a Protein inside a hidden clone of the whole of A
    assert copied.attribute('partners')[0] is p1

    # ...while ordinary mutable values are still copied
    assert copied.attribute('notes') == ['a', 'b']
    assert copied.attribute('notes') is not p0.attribute('notes')
    assert copied.attribute('partners') is not p0.attribute('partners')


@pytest.mark.parametrize('falsy', [0, None, ''])
def test_add_protein_falsy_force_overwrite_does_not_overwrite(falsy):
    P = _proteome(1)
    with pytest.raises(ProteomeException):
        P.add_protein('MMMM', 'replacement', 'U0', force_overwrite=falsy)
    assert P.protein('U0').sequence == SEQ


def test_add_protein_rejects_missing_sequence_and_unique_ID():
    P = Proteome()
    for (sequence, unique_ID) in [(None, 'a'), ('ACD', None), ('ACD', ''), ('ACD', '  ')]:
        with pytest.raises(ProteomeException):
            P.add_protein(sequence, 'name', unique_ID)
        with pytest.raises(ProteomeException):
            P.add_proteins([{'sequence': sequence, 'name': 'name', 'unique_ID': unique_ID}])
    assert len(P) == 0


def test_remove_proteins_is_atomic_and_validates_input():
    P = Proteome([{'sequence': 'ACD', 'name': i, 'unique_ID': i} for i in ['a', 'b', 'c']])

    with pytest.raises(ProteomeException):
        P.remove_proteins(['a', 'typo', 'b'])
    assert P.proteins == ['a', 'b', 'c']

    for bad in [None, 5, P.protein('b')]:
        with pytest.raises(ProteomeException):
            P.remove_proteins(bad)

    P.remove_proteins(['a', 'typo', 'b'], safe=False)
    assert P.proteins == ['c']


def test_proteins_can_be_removed_while_iterating():
    P = _proteome(4)
    for protein in P:
        P.remove_protein(protein.unique_ID)
    assert len(P) == 0


def test_proteome_slicing_with_out_of_range_bounds():
    P = _proteome(3)
    assert [p.unique_ID for p in P[0:2**70]] == ['U0', 'U1', 'U2']
    assert [p.unique_ID for p in P[1:]] == ['U1', 'U2']


# ===========================================================================
# flags are tested for truthiness, not identity
# ===========================================================================
@pytest.mark.parametrize('truthy', [1, np.True_])
def test_truthy_safe_does_not_overwrite_track(truthy):
    P = _proteome(1)
    p = P.protein('U0')
    p.add_track('t', values=[1]*len(SEQ))

    with pytest.raises(ProteinException):
        p.add_track('t', values=[2]*len(SEQ), safe=truthy)
    with pytest.raises(ProteinException):
        p.build_track('t', None, lambda x: {'values': [3]*len(SEQ)}, safe=truthy)
    with pytest.raises(ProteinException):
        p.build_track_values_from_sequence('t', lambda s: [4]*len(s), safe=truthy)

    assert p.get_track_values('t')[0] == 1.0


@pytest.mark.parametrize('falsy', [0, np.False_])
def test_falsy_safe_ignores_missing_annotation(falsy):
    p = _proteome(1).protein('U0')
    p.remove_track(None, safe=falsy)
    p.remove_domain(None, safe=falsy)
    p.remove_site(None, safe=falsy)


def test_truthy_flags_elsewhere():
    P = Proteome([{'sequence': 'ACDEFGHIK*', 'name': 'a', 'unique_ID': 'A'}])
    p = P.protein('A')

    # copy=np.True_ used to change the Protein in place and return None
    assert p.convert_to_valid(copy=np.True_, safe=False) == 'ACDEFGHIK'
    assert p.sequence == 'ACDEFGHIK*'

    p.add_site(1, 's')
    assert isinstance(p.get_sites_by_range(1, 3, return_list=1), list)
    assert isinstance(p.get_sites_by_type('s', return_list=np.True_), list)

    p.add_track('sym', symbols='H'*10)
    with pytest.raises(TrackException):
        p.track('sym').value(1, safe=1)


# ===========================================================================
# protein.py / track.py / domain.py / site.py
# ===========================================================================
def test_track_name_is_validated_and_cast():
    P = _proteome(1)
    p = P.protein('U0')

    for bad in [None, '', '   ']:
        with pytest.raises(ProteinException):
            p.add_track(bad, values=[0]*len(SEQ))
        with pytest.raises(ProteinException):
            p.build_track(bad, None, lambda x: {'values': [0]*len(SEQ)})
        with pytest.raises(ProteinException):
            p.build_track_symbols_from_sequence(bad, lambda s: s)

    p.add_track(5, values=[0]*len(SEQ))
    assert p.track_names == ['5']
    assert P.unique_track_names == ['5']
    assert p.track('5') is not None


def test_track_symbols_are_strings_and_cannot_be_none():
    p = _proteome(1).protein('U0')

    p.add_track('mask', symbols=np.array([1, 0]*10))
    assert p.track('mask').symbol(1) == '1'
    assert all(isinstance(s, str) for s in p.track('mask').symbols)

    with pytest.raises(TrackException):
        p.add_track('gaps', symbols=['H', None]*10)
    assert p.track('gaps', safe=False) is None


def test_build_functions_reject_non_callables():
    p = _proteome(1).protein('U0')
    for call in [lambda: p.build_track_values_from_sequence('t', None),
                 lambda: p.build_track_symbols_from_sequence('t', 'not callable'),
                 lambda: p.build_track('t', None, 'not callable'),
                 lambda: p.build_domain(None, None)]:
        with pytest.raises(ProteinException):
            call()


def test_add_domain_name_clash_with_a_different_domain():
    # (a) an autonamed domain holds the name a different domain would get
    p = _proteome(1).protein('U0')
    p.add_domain(1, 1, 'TM')
    p.add_domain(1, 1, 'TM', autoname=True)          # named TM_1_1_1
    p.add_domain(1, 1, 'TM_1')                       # also 'wants' TM_1_1_1
    assert sorted(d.domain_type for d in p.domains) == ['TM', 'TM', 'TM_1']

    p.add_domain(1, 1, 'TM_1', safe=False, autoname=True)
    assert sorted(d.domain_type for d in p.domains) == ['TM', 'TM', 'TM_1', 'TM_1']

    # (b) a renamed domain holds the name
    P = _proteome(1)
    p = P.protein('U0')
    p.add_domain(6, 9, 'folded')
    p.domain('folded_6_9').update_domain_name('IDR_1_5')
    p.add_domain(1, 5, 'IDR', safe=False)
    assert sorted((d.domain_type, d.start, d.end) for d in p.domains) == [('IDR', 1, 5), ('folded', 6, 9)]
    assert sorted(P.unique_domain_types) == ['IDR', 'folded']

    # a genuine duplicate is still an error (or an over-write)
    with pytest.raises(ProteinException):
        p.add_domain(6, 9, 'folded2')
        p.add_domain(6, 9, 'folded2')


def test_add_domains_is_atomic_with_safe():
    P = _proteome(1)
    p = P.protein('U0')
    p.add_domain(15, 18, 'existing')

    domains = [{'start': 1, 'end': 3, 'domain_type': 'x'},
               {'start': 4, 'end': 6, 'domain_type': 'x'},
               {'start': 7, 'end': 99, 'domain_type': 'x'}]

    with pytest.raises(ShephardException):
        p.add_domains(domains)

    assert p.domain_names == ['existing_15_18']
    assert P.unique_domain_types == ['existing']

    # so fixing the list and re-running works
    domains[2]['end'] = 10
    p.add_domains(domains)
    assert len(p.domains) == 4

    # safe=False still adds what it can
    q = _proteome(1).protein('U0')
    q.add_domains([{'start': 1, 'end': 3, 'domain_type': 'x'}, {'start': 7, 'end': 99, 'domain_type': 'x'}], safe=False)
    assert q.domain_names == ['x_1_3']


def test_get_domains_by_type_non_string_with_imperfect_match():
    p = _proteome(1).protein('U0')
    p.add_domain(1, 5, 'IDR')
    for bad in [None, ['IDR'], 5]:
        with pytest.raises(ProteinException):
            p.get_domains_by_type(bad, perfect_match=False)


def test_unhashable_names_are_handled():
    P = _proteome(1)
    p = P.protein('U0')
    p.add_domain(1, 5, 'IDR')
    p.add_site(3, 'phos')
    p.add_track('t', values=[0]*len(SEQ))

    for obj in [P, p, p.domains[0], p.sites[0], p.track('t')]:

        # looking up (or removing) a name that can never be a key follows safe
        assert obj.attribute(['x'], safe=False) is None
        obj.remove_attribute({}, safe=False)
        with pytest.raises(ShephardException):
            obj.attribute(['x'])
        with pytest.raises(ShephardException):
            obj.remove_attribute({})

        # ...but adding one is always an error
        with pytest.raises(ShephardException):
            obj.add_attribute(['x'], 1)
        with pytest.raises(ShephardException):
            obj.add_attribute(['x'], 1, safe=False)

    assert p.track(['x'], safe=False) is None
    assert p.domain(['x'], safe=False) is None
    assert p.get_track_values(['x'], safe=False) is None
    assert P.get_tracks_by_name([]) == []


def test_cast_position_rejects_underscores_and_survives_overflow():
    with pytest.raises(UtilitiesException):
        general_utilities.cast_position('1_0')
    with pytest.raises(UtilitiesException):
        general_utilities.cast_position(Fraction(10**400))
    assert general_utilities.cast_position(' 10 ') == 10

    p = _proteome(1).protein('U0')
    with pytest.raises(ProteinException):
        p.residue('1_0')
    with pytest.raises(ProteinException):
        p.add_site('1_0', 's')


def test_domain_inside_domain_validates_position():
    p = _proteome(1).protein('U0')
    p.add_domain(3, 6, 'IDR')
    d = p.domain('IDR_3_6')

    assert d.inside_domain('4') is True
    assert d.inside_domain(7) is False
    for bad in [3.5, None, True, 'abc']:
        with pytest.raises(DomainException):
            d.inside_domain(bad)


def test_domain_overlap_requires_domains():
    p = _proteome(1).protein('U0')
    p.add_domain(3, 6, 'IDR')
    p.add_domain(5, 9, 'folded')
    d = p.domain('IDR_3_6')

    assert d.domain_overlap(p.domain('folded_5_9')) is True
    for bad in [None, 'IDR_3_6']:
        with pytest.raises(DomainException):
            d.domain_overlap(bad)
        with pytest.raises(ShephardException):
            domain_tools.domain_overlap(d, bad)
        with pytest.raises(ShephardException):
            domain_tools.domain_overlap_fraction(bad, d)


def test_update_domain_name_rejects_empty_names():
    p = _proteome(1).protein('U0')
    p.add_domain(1, 3, 'IDR')
    for bad in [None, '', '  ']:
        with pytest.raises(DomainException):
            p.domains[0].update_domain_name(bad)
    assert p.domain_names == ['IDR_1_3']


def test_site_get_domains_validates_offset_without_domains():
    p = _proteome(1).protein('U0')
    p.add_site(5, 'phos')
    site = p.sites[0]

    # previously only raised if the protein had at least one domain
    for bad in [-1, 'abc']:
        with pytest.raises(ShephardException):
            site.get_domains(offset=bad)
    assert site.get_domains(offset=2) == []


# ===========================================================================
# interfaces - reading
# ===========================================================================
def test_readers_are_atomic_with_safe(tmp_path):

    # sites (which are not unique, so a re-run used to add duplicates)
    P = _proteome()
    fn = _write(tmp_path / 'sites.tsv', 'U0\t3\tphos\tS\t1.0\nU1\t50\tphos\tS\t1.0\n')
    with pytest.raises(ShephardException):
        si_sites.add_sites_from_file(P, fn, verbose=False)
    assert P.sites == []
    _write(fn, 'U0\t3\tphos\tS\t1.0\nU1\t5\tphos\tS\t1.0\n')
    si_sites.add_sites_from_file(P, fn, verbose=False)
    assert len(P.sites) == 2

    # domains
    P = _proteome()
    P.protein('U0').add_domain(10, 12, 'existing')
    fn = _write(tmp_path / 'domains.tsv', 'U0\t1\t5\tIDR\nU1\t1\t5\tIDR\nU1\t7\t50\tIDR\n')
    with pytest.raises(ShephardException):
        si_domains.add_domains_from_file(P, fn, verbose=False)
    assert [d.domain_name for d in P.domains] == ['existing_10_12']

    # tracks
    P = _proteome()
    values = '\t'.join(['0.5']*len(SEQ))
    fn = _write(tmp_path / 'tracks.tsv', f'U0\tt\t{values}\nU1\tt\t0.5\t0.5\n')
    with pytest.raises(ShephardException):
        si_tracks.add_tracks_from_file(P, fn, 'values', verbose=False)
    assert P.tracks == []
    assert P.unique_track_names == []

    # proteins
    P = _proteome()
    fn = _write(tmp_path / 'proteins.tsv', 'N1\tnew\tACD\nU1\tduplicate\tACD\n')
    with pytest.raises(ShephardException):
        si_proteins.add_proteins_from_file(P, fn, verbose=False)
    assert P.proteins == ['U0', 'U1']

    # protein attributes
    P = _proteome()
    P.protein('U1').add_attribute('b', 'already here')
    fn = _write(tmp_path / 'attributes.tsv', 'U0\ta:1\tb:2\nU1\ta:1\tb:2\n')
    with pytest.raises(ShephardException):
        si_protein_attributes.add_protein_attributes_from_file(P, fn, verbose=False)
    assert P.protein('U0').attributes == []
    assert P.protein('U1').attributes == ['b']


def test_readers_still_skip_with_safe_false(tmp_path):
    P = _proteome()
    fn = _write(tmp_path / 'sites.tsv', 'U0\t3\tphos\tS\t1.0\nU1\t50\tphos\tS\t1.0\n')
    si_sites.add_sites_from_file(P, fn, safe=False, verbose=False)
    assert len(P.sites) == 1


def test_skipped_annotation_warning_gives_the_cause(tmp_path, capsys):
    P = _proteome()
    fn = _write(tmp_path / 'domains.tsv', 'U0\t1\t50\tIDR\n')
    si_domains.add_domains_from_file(P, fn, safe=False, verbose=True)
    assert 'falls outside' in capsys.readouterr().out


def test_empty_unique_ID_is_malformed_for_every_delimiter(tmp_path):

    # with a tab delimiter the leading tab used to be stripped, shifting
    # every column one to the left
    fn = _write(tmp_path / 'proteins.tsv', 'A1\tgood protein\tACDEFG\n\tprotein with no ID\tMKVLAAGG\tgene:xyz\n')
    with pytest.raises(InterfaceException) as e:
        si_proteins.add_proteins_from_file(Proteome(), fn, skip_bad=False)
    assert 'unique_ID (column 1) is empty' in str(e.value)

    for (name, delimiter) in [('domains.tsv', '\t'), ('domains.csv', ',')]:
        fn = _write(tmp_path / name, delimiter.join(['', '1', '5', 'IDR']) + '\n')
        with pytest.raises(InterfaceException) as e:
            si_domains.add_domains_from_file(_proteome(), fn, delimiter=delimiter, skip_bad=False)
        assert 'unique_ID (column 1) is empty' in str(e.value)


def test_lines_of_only_delimiters_are_blank_lines(tmp_path):
    lines = 'U0,1,5,IDR,,\n' + ',,,,,\n'*12 + 'U1,1,5,IDR,,\n'
    fn = _write(tmp_path / 'blank.csv', lines)
    P = _proteome()
    si_domains.add_domains_from_file(P, fn, delimiter=',', skip_bad=False)
    assert len(P.domains) == 2


def test_nothing_matched_warning_only_when_nothing_matched(tmp_path, capsys):
    P = _proteome()

    # U0 IS in the Proteome; its line is just malformed
    fn = _write(tmp_path / 'w.tsv', 'U0\tX\t5\tIDR\nZZ\t1\t5\tIDR\n')
    si_domains.add_domains_from_file(P, fn)
    assert 'None of the' not in capsys.readouterr().out

    fn = _write(tmp_path / 'w2.tsv', 'ZZ\t1\t5\tIDR\n')
    si_domains.add_domains_from_file(P, fn)
    assert 'None of the 1 annotation line(s)' in capsys.readouterr().out


def test_byte_order_mark_in_the_middle_of_a_file(tmp_path):
    fn = tmp_path / 'both.tsv'
    with open(fn, 'wb') as fh:
        fh.write(b'\xef\xbb\xbfU0\t1\t5\tIDR\n' + b'\xef\xbb\xbfU1\t1\t5\tIDR\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, str(fn), skip_bad=False)
    assert len(P.domains) == 2


def test_numbers_with_underscores_are_malformed(tmp_path):
    P = _proteome()
    values = '\t'.join(['0_5']*len(SEQ))

    for (reader, text) in [(lambda fn: si_sites.add_sites_from_file(P, fn, skip_bad=False), 'U0\t1_5\tphos\tS\t0.5\n'),
                           (lambda fn: si_sites.add_sites_from_file(P, fn, skip_bad=False), 'U0\t15\tphos\tS\t0_5\n'),
                           (lambda fn: si_domains.add_domains_from_file(P, fn, skip_bad=False), 'U0\t1\t1_5\tIDR\n'),
                           (lambda fn: si_tracks.add_tracks_from_file(P, fn, 'values', skip_bad=False), f'U0\tt\t{values}\n')]:
        fn = _write(tmp_path / 'underscore.tsv', text)
        with pytest.raises(InterfaceException):
            reader(fn)

    assert P.sites == [] and P.domains == [] and P.tracks == []


def test_domain_attributes_new_domain_on_two_lines(tmp_path):
    fn = _write(tmp_path / 'da.tsv', 'U0\t2\t6\tNEW\tx:1\nU0\t2\t6\tNEW\ty:1\n')

    for safe in [True, False]:
        P = _proteome(1)
        si_domains.add_domain_attributes_from_file(P, fn, safe=safe, verbose=False)
        assert len(P.domains) == 1
        d = P.domains[0]
        assert {k: d.attribute(k) for k in d.attributes} == {'x': '1', 'y': '1'}


def test_domain_attributes_from_dictionary_validates_input():
    def proteome():
        P = _proteome(1)
        P.protein('U0').add_domain(2, 5, 'IDR')
        return P

    for entry in [{'start': 2.7, 'end': 5.9, 'domain_type': 'IDR', 'attributes': {'x': '1'}},
                  {'start': float('inf'), 'end': 5, 'domain_type': 'IDR'},
                  {'start': 2, 'end': 5, 'domain_type': 'IDR', 'attributes': ['x']}]:
        P = proteome()
        with pytest.raises(InterfaceException):
            si_domains.add_domain_attributes_from_dictionary(P, {'U0': [entry]})
        assert P.domains[0].attributes == []


# ===========================================================================
# interfaces - writing
# ===========================================================================
def test_write_all_tracks_separate_files_filename_clash(tmp_path):
    P = _proteome(1)
    p = P.protein('U0')
    p.add_track('pLDDT (v1)', values=[1.0]*len(SEQ))
    p.add_track('pLDDT [v1]', values=[2.0]*len(SEQ))

    with pytest.raises(InterfaceException):
        si_tracks.write_all_tracks_separate_files(P, str(tmp_path))
    assert os.listdir(tmp_path) == []

    # names that only differ in case clash on a case-insensitive filesystem
    P = _proteome(1)
    P.protein('U0').add_track('Disorder', values=[1.0]*len(SEQ))
    P.protein('U0').add_track('disorder', values=[2.0]*len(SEQ))
    with pytest.raises(InterfaceException):
        si_tracks.write_all_tracks_separate_files(P, str(tmp_path))

    P = _proteome(1)
    P.protein('U0').add_track('a', values=[1.0]*len(SEQ))
    P.protein('U0').add_track('b', symbols='H'*len(SEQ))
    si_tracks.write_all_tracks_separate_files(P, str(tmp_path))
    assert sorted(os.listdir(tmp_path)) == ['shephard_track_a.tsv', 'shephard_track_b.tsv']


def test_symbols_track_round_trips_or_is_skipped_by_the_writers(tmp_path, capsys):

    # a symbol containing the delimiter is cleaned, as every other field is
    P = _proteome(1)
    P.protein('U0').add_track('ss', symbols=['a,b'] + ['c']*(len(SEQ) - 1))
    fn = str(tmp_path / 'ss.csv')
    si_tracks.write_tracks(P, fn, 'ss', delimiter=',')
    Q = _proteome(1)
    si_tracks.add_tracks_from_file(Q, fn, 'symbols', delimiter=',', skip_bad=False)
    assert Q.protein('U0').track('ss').symbols == ['a b'] + ['c']*(len(SEQ) - 1)

    # a blank symbol cannot be stored in a Tracks file, so that Track is 
    # skipped (and reported) while every other Track is still written
    P = _proteome(3)
    P.protein('U0').add_track('dssp', symbols='H'*len(SEQ))
    P.protein('U1').add_track('dssp', symbols=['H', ' ']*(len(SEQ)//2))
    P.protein('U2').add_track('dssp', symbols='E'*len(SEQ))
    all_tracks = [p.track('dssp') for p in P]

    def written_unique_IDs(filename):
        with open(filename) as fh:
            return [line.split('\t')[0] for line in fh]

    for (writer, arguments) in [(si_tracks.write_tracks, (P, str(tmp_path / 'dssp.tsv'), 'dssp')),
                                (si_tracks.write_all_symbols_tracks_single_file, (P, str(tmp_path / 'dssp.tsv'))),
                                (si_tracks.write_tracks_from_list, (all_tracks, str(tmp_path / 'dssp.tsv')))]:
        capsys.readouterr()
        writer(*arguments)

        assert written_unique_IDs(str(tmp_path / 'dssp.tsv')) == ['U0', 'U2']

        # the warning says how many Tracks were skipped, and which
        warning = capsys.readouterr().out
        assert 'WARNING: 1 symbols track(s) were NOT written' in warning
        assert '[dssp] in protein [U1]' in warning

    # what was written can be read back
    Q = _proteome(3)
    si_tracks.add_tracks_from_file(Q, str(tmp_path / 'dssp.tsv'), 'symbols', skip_bad=False)
    assert [p.unique_ID for p in Q if p.track('dssp', safe=False) is not None] == ['U0', 'U2']

    # nothing is printed when nothing is skipped
    capsys.readouterr()
    si_tracks.write_tracks(Q, str(tmp_path / 'dssp.tsv'), 'dssp')
    assert capsys.readouterr().out == ''

    # and a long list of skipped Tracks is summarised rather than listed
    n_proteins = si_tracks.MAX_SKIPPED_TRACKS_REPORTED + 3
    P = _proteome(n_proteins)
    for p in P:
        p.add_track('dssp', symbols=[' ']*len(SEQ))
    si_tracks.write_tracks(P, str(tmp_path / 'dssp.tsv'), 'dssp')
    warning = capsys.readouterr().out
    assert f'WARNING: {n_proteins} symbols track(s) were NOT written' in warning
    assert warning.count('[dssp] in protein') == si_tracks.MAX_SKIPPED_TRACKS_REPORTED
    assert 'and 3 more' in warning
    assert written_unique_IDs(str(tmp_path / 'dssp.tsv')) == []


def test_write_from_list_functions_accept_generators_and_reject_single_objects(tmp_path):
    P = _proteome(1)
    p = P.protein('U0')
    p.add_domain(1, 5, 'IDR')
    p.add_site(3, 'phos', 'S', 1.0)
    p.add_track('t', values=[1]*len(SEQ))
    d, s, t = p.domains[0], p.sites[0], p.track('t')

    for (writer, obj) in [(si_domains.write_domains_from_list, d),
                          (si_sites.write_sites_from_list, s),
                          (si_tracks.write_tracks_from_list, t)]:
        fn = str(tmp_path / 'out.tsv')

        # a generator used to be exhausted by the type check, so an empty
        # file was written
        writer((x for x in [obj]), fn)
        with open(fn) as fh:
            assert len(fh.readlines()) == 1

        for bad in [obj, None, 'a string']:
            with pytest.raises(InterfaceException):
                writer(bad, fn)


def test_writers_reject_unwritable_paths(tmp_path):
    P = _proteome(1)
    with pytest.raises(InterfaceException):
        si_domains.write_domains(P, '')

    for bad in [None, 'not a proteome']:
        with pytest.raises(InterfaceException):
            si_tracks.write_all_values_tracks_single_file(bad, str(tmp_path / 'x.tsv'))
        with pytest.raises(InterfaceException):
            si_tracks.write_all_symbols_tracks_single_file(bad, str(tmp_path / 'x.tsv'))

    if os.name != 'nt' and os.geteuid() != 0:
        read_only = tmp_path / 'read_only'
        read_only.mkdir()
        os.chmod(read_only, 0o555)
        try:
            with pytest.raises(InterfaceException):
                si_sites.write_sites(P, str(read_only / 'x.tsv'))
        finally:
            os.chmod(read_only, 0o755)


def test_add_proteins_from_dictionary_non_string_sequence():
    P = _proteome(1)

    # the error message used to call len() on the sequence, which raised a
    # TypeError that hid the real problem
    with pytest.raises(ShephardException):
        si_proteins.add_proteins_from_dictionary(P, {'U0': {'name': 'x', 'sequence': 5}}, verbose=False)


def test_as_list_and_parse_float_helpers():
    assert interface_tools.as_list((i for i in range(3)), 'f', 'things') == [0, 1, 2]
    with pytest.raises(InterfaceException):
        interface_tools.as_list(5, 'f', 'things')

    assert interface_tools.parse_float(' 1.5 ') == 1.5
    assert np.isnan(interface_tools.parse_float('nan'))
    for bad in ['1_5', '', 'abc']:
        with pytest.raises(InterfaceException):
            interface_tools.parse_float(bad)


# ===========================================================================
# names that could not be read back from a file are refused when assigned
# ===========================================================================
UNWRITABLE_UNIQUE_IDS = ['#P1', ' P1', 'P1 ', '\tP1', 'P1\n', ' #P1']
UNWRITABLE_ATTRIBUTE_NAMES = ['', ' ', '\t', ' key', 'key ', 'key\n']


@pytest.mark.parametrize('unique_ID', UNWRITABLE_UNIQUE_IDS)
def test_unique_ID_that_cannot_be_written_is_refused(unique_ID):

    P = _proteome(1)
    source = Proteome()
    unchecked_protein = shephard.proteome.Protein(SEQ, 'n', source, unique_ID)

    for add in [lambda: P.add_protein(SEQ, 'n', unique_ID),
                lambda: P.add_proteins([{'sequence': SEQ, 'name': 'n', 'unique_ID': 'ok', 'attributes': None},
                                        {'sequence': SEQ, 'name': 'n', 'unique_ID': unique_ID, 'attributes': None}]),
                lambda: P.add_proteins([unchecked_protein]),
                lambda: Proteome([{'sequence': SEQ, 'name': 'n', 'unique_ID': unique_ID, 'attributes': None}]),
                lambda: si_proteins.add_proteins_from_dictionary(P, {unique_ID: {'sequence': SEQ, 'name': 'n', 'unique_ID': unique_ID, 'attributes': None}})]:
        with pytest.raises(ProteomeException):
            add()

        # and nothing was added along the way
        assert P.proteins == ['U0']


def test_unique_ID_that_can_be_written_round_trips(tmp_path):

    # a '#' or whitespace INSIDE a unique_ID is fine, as is a unique_ID that
    # is not a string (it is cast to one)
    unique_IDs = ['P1', 'P#1', 'sp|P04637|P53_HUMAN', 'two words', 12]
    P = Proteome()
    for unique_ID in unique_IDs:
        P.add_protein(SEQ, 'n', unique_ID)

    fn = str(tmp_path / 'proteins.tsv')
    si_proteins.write_proteins(P, fn)
    Q = Proteome()
    si_proteins.add_proteins_from_file(Q, fn, skip_bad=False)
    assert Q.proteins == [str(unique_ID) for unique_ID in unique_IDs]


@pytest.mark.parametrize('name', UNWRITABLE_ATTRIBUTE_NAMES)
def test_attribute_name_that_cannot_be_written_is_refused(name):

    P = _proteome(1)
    p = P.protein('U0')
    p.add_domain(1, 5, 'IDR')
    p.add_site(3, 'phos')
    p.add_track('t', values=[1.0]*len(SEQ))
    before = _book_keeping(P)

    # add_attribute() on every kind of object
    for (annotated_object, exception) in [(P, ProteomeException),
                                          (p, ProteinException),
                                          (p.domains[0], DomainException),
                                          (p.sites[0], SiteException),
                                          (p.track('t'), TrackException)]:
        for safe in [True, False]:
            with pytest.raises(exception):
                annotated_object.add_attribute(name, 'value', safe=safe)
        assert annotated_object.attributes == []

    # and everything that takes an attributes dictionary
    for (build, exception) in [(lambda: Proteome(attributes={name: 'value'}), ProteomeException),
                               (lambda: P.add_protein(SEQ, 'n', 'new', attributes={name: 'value'}), ProteinException),
                               (lambda: p.add_domain(10, 15, 'new_domain_type', attributes={name: 'value'}), DomainException),
                               (lambda: p.add_site(5, 'new_site_type', attributes={name: 'value'}), SiteException),
                               (lambda: p.add_track('new_track', values=[1.0]*len(SEQ), attributes={name: 'value'}), TrackException)]:
        with pytest.raises(exception):
            build()

    # none of which left anything behind
    assert P.proteins == ['U0']
    assert (len(p.domains), len(p.sites), len(p.tracks)) == (1, 1, 1)
    assert _book_keeping(P) == before


def test_attribute_name_that_can_be_written_round_trips(tmp_path):

    # whitespace INSIDE a name is fine, as is a name that is not a string
    P = _proteome(1)
    p = P.protein('U0')
    for name in ['gene', 'two words', '#hash', 7]:
        p.add_attribute(name, 'value')

    fn = str(tmp_path / 'attributes.tsv')
    si_protein_attributes.write_protein_attributes(P, fn)
    Q = _proteome(1)
    si_protein_attributes.add_protein_attributes_from_file(Q, fn, skip_bad=False)
    assert sorted(Q.protein('U0').attributes) == ['#hash', '7', 'gene', 'two words']


def test_reading_attributes_with_unwritable_name_is_atomic_with_safe():

    # the name check is one more way a 'safe' read can fail part-way through,
    # so it must leave nothing behind
    P = _proteome(2)
    attributes = {'U0': {'gene': 'TP53'}, 'U1': {' padded': 'value'}}
    with pytest.raises(ShephardException):
        si_protein_attributes.add_protein_attributes_from_dictionary(P, attributes, safe=True)
    assert [p.attributes for p in P] == [[], []]


# ===========================================================================
# apis - uniprot
# ===========================================================================
def _location(start, end):
    return {'start': {'value': start, 'modifier': 'EXACT'}, 'end': {'value': end, 'modifier': 'EXACT'}}


def _run_uniprot(monkeypatch, records, accessions=('P04637',), sequences=None, **kwargs):
    """
    Runs annotate_proteome_with_uniprot() against a fake UniProt that serves
    the passed records, and returns the Proteome and the summary.
    """
    sequences = sequences or {}
    P = Proteome([{'sequence': sequences.get(a, SEQ*3), 'name': a, 'unique_ID': a} for a in accessions])
    by_accession = {r['primaryAccession']: r for r in records}

    def fake_get(url, timeout=30, n_retries=3):
        asked = url.split('accessions=')[1].split('&')[0].split('%2C')
        return {'results': [by_accession[a] for a in asked if a in by_accession]}

    monkeypatch.setattr(uniprot, '_http_get_json', fake_get)
    return (P, uniprot.annotate_proteome_with_uniprot(P, verbose=False, **kwargs))


def test_uniprot_single_protein_is_atomic_when_track_type_clashes(monkeypatch):
    P = Proteome([{'sequence': SEQ*3, 'name': 'a', 'unique_ID': 'P04637'},
                  {'sequence': SEQ*3, 'name': 'b', 'unique_ID': 'Q9UJX3'}])
    P.protein('Q9UJX3').add_track('uniprot_secondary_structure', values=[0.0]*60)

    record = {'primaryAccession': 'P04637', 'sequence': {'value': SEQ*3},
              'features': [{'type': 'Domain', 'location': _location(5, 20), 'description': 'd'},
                           {'type': 'Modified residue', 'location': _location(7, 7), 'description': 'Phosphoserine'},
                           {'type': 'Helix', 'location': _location(3, 9), 'description': ''}]}
    monkeypatch.setattr(uniprot, '_http_get_json', lambda url, timeout=30, n_retries=3: {'results': [record]})

    p = P.protein('P04637')
    with pytest.raises(APIException):
        uniprot.annotate_protein_with_uniprot(p, secondary_structure_track=True, safe=True)

    assert p.domains == [] and p.sites == [] and p.tracks == []


def test_uniprot_arguments_are_validated_before_any_request(monkeypatch):
    def no_request(*args, **kwargs):
        raise AssertionError('a request was made')

    monkeypatch.setattr(uniprot, '_http_get_json', no_request)
    P = Proteome([{'sequence': SEQ, 'name': 'a', 'unique_ID': 'P04637'}])

    for bad in [{'timeout': -1}, {'timeout': 'abc'}, {'timeout': float('nan')}, {'timeout': True},
                {'n_retries': -1}, {'n_retries': '3'}, {'prefix': None}, {'prefix': 5}]:
        for safe in [True, False]:
            with pytest.raises(APIException):
                uniprot.annotate_proteome_with_uniprot(P, safe=safe, verbose=False, **bad)
            with pytest.raises(APIException):
                uniprot.annotate_protein_with_uniprot(P.protein('P04637'), safe=safe, verbose=False, **bad)


def test_uniprot_inactive_entry_reported_without_sequence_check(monkeypatch):
    inactive = {'primaryAccession': 'P04637', 'entryType': 'Inactive', 'inactiveReason': {'inactiveReasonType': 'DELETED'}}

    (_, summary) = _run_uniprot(monkeypatch, [inactive], safe=False, verify_sequence=False)
    assert summary['P04637'].get('error') == 'inactive entry'

    with pytest.raises(APIException):
        _run_uniprot(monkeypatch, [inactive], safe=True, verify_sequence=False)


def test_uniprot_unexpected_types_in_a_feature(monkeypatch):
    def run(feature):
        record = {'primaryAccession': 'P04637', 'sequence': {'value': SEQ*3}, 'features': [feature]}
        (P, summary) = _run_uniprot(monkeypatch, [record], safe=False)
        return (P.domains, summary['P04637'])

    # not lists: ignored, the feature is still added
    for key in ['evidences', 'featureCrossReferences']:
        (domains, summary) = run({'type': 'Domain', 'location': _location(5, 9), key: 5})
        assert len(domains) == 1

    # a type that is not a string is not a feature we know
    (domains, summary) = run({'type': ['Domain'], 'location': _location(5, 9)})
    assert domains == []

    # non-integer positions are unusable (not truncated)
    for (start, end) in [(2.7, 9.9), (float('inf'), float('inf'))]:
        (domains, summary) = run({'type': 'Domain', 'location': _location(start, end)})
        assert domains == []
        assert summary['skipped'] == 1


def test_uniprot_skipped_feature_counted_once(monkeypatch):
    record = {'primaryAccession': 'P04637', 'sequence': {'value': SEQ*3},
              'features': [{'type': 'Helix', 'location': _location(58, 65)}]}
    (_, summary) = _run_uniprot(monkeypatch, [record], safe=False, verify_sequence=False,
                                secondary_structure=True, secondary_structure_track=True)
    assert summary['P04637']['skipped'] == 1
    assert summary['P04637']['tracks'] == 1


def test_uniprot_primary_accession_wins_across_batches(monkeypatch):
    sequence_2 = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ'
    record_a = {'primaryAccession': 'P04637', 'secondaryAccessions': ['Q9UJX3'], 'sequence': {'value': SEQ*3},
                'features': [{'type': 'Domain', 'location': _location(5, 20)}]}
    record_b = {'primaryAccession': 'Q9UJX3', 'sequence': {'value': sequence_2},
                'features': [{'type': 'Domain', 'location': _location(2, 8)}]}

    for safe in [True, False]:
        (_, summary) = _run_uniprot(monkeypatch, [record_a, record_b], accessions=('P04637', 'Q9UJX3'),
                                    sequences={'Q9UJX3': sequence_2}, chunk_size=1, safe=safe)
        assert summary['Q9UJX3'] == {'domains': 1, 'sites': 0, 'tracks': 0, 'skipped': 0}


def test_uniprot_accession_from_bytes():
    with pytest.raises(UtilitiesException):
        uniprot.uniprot_accession_from_line(b'sp|P04637|P53_HUMAN')


# ===========================================================================
# apis - metapredict, albatross and fasta
# ===========================================================================
def test_metapredict_names_are_checked_before_predicting(monkeypatch):
    def no_prediction(*args, **kwargs):
        raise AssertionError('a prediction was run')

    monkeypatch.setattr(metapredict_api, '_check_metapredict', lambda: None)
    monkeypatch.setattr(metapredict_api, '_predict', no_prediction)
    P = _proteome()

    for bad in [None, '', '  ']:
        with pytest.raises(APIException):
            metapredict_api.annotate_proteome_with_disorder_track(P, name=bad)
        with pytest.raises(APIException):
            metapredict_api.annotate_proteome_with_disordered_domains(P, name=bad)
        with pytest.raises(APIException):
            metapredict_api.annotate_proteome_with_disordered_domains(P, annotate_folded_domains=True, folded_domain_name=bad)
        with pytest.raises(APIException):
            metapredict_api.annotate_proteome_with_disorder_tracks_and_disordered_domains(P, domain_name=bad)
        with pytest.raises(APIException):
            metapredict_api.annotate_proteome_with_disorder_tracks_and_disordered_domains(P, track_name=bad)

    assert P.domains == [] and P.tracks == []


def test_albatross_attribute_names_must_differ(monkeypatch):
    def fake_batch_predict(seqs, network, gpuid, show_progress_bar):
        return {k: [s, 1.0 if network == 'scaled_rg' else 2.0] for (k, s) in seqs.items()}

    monkeypatch.setattr(albatross_api, 'batch_predict', fake_batch_predict)

    for safe in [True, False]:
        P = _proteome()
        P.protein('U0').add_domain(1, 10, 'IDR')
        with pytest.raises(APIException):
            albatross_api.annotate_proteome_with_dimensions(P, rg_name='dim', re_name='dim', safe=safe)
        with pytest.raises(APIException):
            albatross_api.annotate_domains_with_dimensions(P, 'IDR', rg_name='dim', re_name='dim', safe=safe)
        assert all(p.attributes == [] for p in P)


def test_fasta_writer_refuses_headers_that_cannot_be_read_back(tmp_path):
    fn = str(tmp_path / 'out.fasta')

    def write(name, attributes, include):
        P = Proteome([{'sequence': 'ACDEFGHIKL', 'name': name, 'unique_ID': 'u', 'attributes': attributes}])
        fasta.proteome_to_fasta(fn, P, include_attributes_in_header=include)

    for (name, attributes, include) in [('kinase SHPRD_ATTRIBUTES=x=1 inside', {}, False),
                                        ('n', {'note': 'see SHPRD_ATTRIBUTES=docs', 'gene': 'TP53'}, True),
                                        ('n', {'a=b': 'first', 'a-b': 'second'}, True)]:
        with pytest.raises(APIException):
            write(name, attributes, include)

    # an empty attribute name is refused when it is assigned, so never 
    # reaches the writer
    with pytest.raises(ProteinException):
        write('n', {'': 'value'}, True)

    # and an ordinary header still round-trips
    write('a protein', {'gene': 'TP53', 'note': 'a=b'}, True)
    q = fasta.shephard_fasta_to_proteome(fn).protein('u')
    assert q.name == 'a protein'
    assert {k: q.attribute(k) for k in q.attributes} == {'gene': 'TP53', 'note': 'a=b'}


# ===========================================================================
# tools
# ===========================================================================
def _track_proteome(values):
    P = Proteome()
    P.add_protein('A'*len(values), 'n', 'u')
    P.protein('u').add_track('t', values=values)
    return P


def _as_ints(values):
    return [int(v) for v in values]


def test_build_domains_rejects_non_binary_binerize_output():
    P = _track_proteome([0.1*i for i in range(20)])

    # the first of these is the realistic one - passing the raw scores
    # through without thresholding them
    for binerize in [lambda v: v, lambda v: [0.99]*len(v), lambda v: [1.9]*len(v), lambda v: [float('inf')]*len(v)]:
        with pytest.raises(DomainException):
            domain_tools.build_domains_from_track_values(P, 't', binerize, 'D', gap_closure=0, minimum_region_size=1, verbose=False)

    # floats and booleans that ARE 0 or 1 are fine
    for binerize in [lambda v: [1.0]*len(v), lambda v: np.array([True]*len(v))]:
        d = domain_tools.build_domains_from_track_values(P, 't', binerize, 'D', verbose=False)
        assert d == {'u': [{'start': 1, 'end': 20, 'domain_type': 'D'}]}


def test_build_domains_does_not_drop_short_proteins():
    def build(values, **kwargs):
        return domain_tools.build_domains_from_track_values(_track_proteome(values), 't', _as_ints, 'D', verbose=False, **kwargs)

    # shorter than 3*gap_closure + 1, but with a region that is long enough
    assert build([1]*9, minimum_region_size=5) == {'u': [{'start': 1, 'end': 9, 'domain_type': 'D'}]}

    # exactly 3*gap_closure long, so the closing window fits exactly
    assert build([1]*5 + [0]*5 + [1]*5, minimum_region_size=5, gap_closure=5) == {'u': [{'start': 1, 'end': 15, 'domain_type': 'D'}]}
    assert build([1, 1, 1, 0, 0, 0, 1, 1, 1], minimum_region_size=5) == {'u': [{'start': 1, 'end': 9, 'domain_type': 'D'}]}

    # nothing to find is still nothing
    assert build([0]*4, minimum_region_size=1) == {}
    assert build([1], minimum_region_size=1) == {'u': [{'start': 1, 'end': 1, 'domain_type': 'D'}]}


def test_build_domains_validates_arguments():
    P = _track_proteome([1]*20)
    with pytest.raises(ShephardException):
        domain_tools.build_domains_from_track_values(P.protein('u'), 't', _as_ints, 'D')
    with pytest.raises(DomainException):
        domain_tools.build_domains_from_track_values(P, 't', 5, 'D')
    for bad in [None, '', '  ']:
        with pytest.raises(DomainException):
            domain_tools.build_domains_from_track_values(P, 't', _as_ints, bad)


def test_build_site_density_vector_requires_a_protein():
    P = Proteome()
    P.add_protein('A'*30, 'n', 'u')
    p = P.protein('u')
    p.add_site(7, 'x')
    p.add_domain(5, 14, 'd')

    # a Domain used to be accepted, and gave a vector with the site in the
    # wrong place (or an IndexError)
    for bad in [p.domain('d_5_14'), None, P]:
        with pytest.raises(ShephardException):
            site_tools.build_site_density_vector(bad, window_size=1)


def test_find_string_positions_never_returns_a_position_past_the_end():
    assert sequence_tools.find_string_positions('P*', 'APA') == [1, 2, 3]
    assert sequence_tools.find_string_positions('$', 'APA') == []
    assert sequence_tools.find_string_positions('A', 'APA') == [1, 3]

    for bad in [None, 5]:
        with pytest.raises(ShephardException):
            sequence_tools.find_string_positions('A', bad)


def test_build_mega_string_requires_objects_with_sequences():
    P = _proteome()
    assert sequence_tools.build_mega_string(list(P)) == SEQ*2
    assert sequence_tools.build_mega_string(list(P), return_as_list=True) == [SEQ, SEQ]

    # a list of unique_IDs is an easy mistake
    for bad in [P.proteins, P.protein('U0')]:
        with pytest.raises(ShephardException):
            sequence_tools.build_mega_string(bad)


def test_cast_attributes_is_atomic():
    p = _proteome(1).protein('U0')
    for (k, v) in (('a', '1.5'), ('b', '2'), ('c', 'xx')):
        p.add_attribute(k, v)

    with pytest.raises(ValueError):
        attribute_tools.cast_attributes(p)
    assert {k: p.attribute(k) for k in p.attributes} == {'a': '1.5', 'b': '2', 'c': 'xx'}

    attribute_tools.cast_attributes(p, skip_failed=True)
    assert {k: p.attribute(k) for k in p.attributes} == {'a': 1.5, 'b': 2.0, 'c': 'xx'}

    # skip_failed covers an overflow too
    p.add_attribute('big', float('inf'))
    attribute_tools.cast_attributes(p, include='big', cast_type=int, skip_failed=True)
    assert p.attribute('big') == float('inf')


def test_experimental_sample_size_accepts_numpy_integers():
    P = Proteome()
    P.add_protein('A'*40, 'n', 'u')
    p = P.protein('u')
    p.add_domain(5, 14, 'd')
    for position in [6, 20, 30]:
        p.add_site(position, 'x')

    experimental.get_site_density_in_domain_normalized_by_protein(p.domain('d_5_14'), 'x', sample_size=np.int64(5))


# ===========================================================================
# packaging
# ===========================================================================
def test_public_names_are_exported():
    for name in ['Proteome', 'get_data', 'get_version']:
        assert name in shephard.__all__
        assert hasattr(shephard, name)


# sub-packages that are not part of what SHEPHARD promises is typed
UNTYPED_SUBPACKAGES = ['shephard.tests']

# modules that are generated when SHEPHARD is installed, rather than written
GENERATED_MODULES = ['shephard._version']


def _shephard_modules(package):
    """
    Returns every module in the passed package (and its sub-packages), other 
    than those in UNTYPED_SUBPACKAGES and GENERATED_MODULES.
    """
    modules = [package]
    for module_info in pkgutil.iter_modules(package.__path__, package.__name__ + '.'):
        if module_info.name in UNTYPED_SUBPACKAGES or module_info.name in GENERATED_MODULES:
            continue
        module = importlib.import_module(module_info.name)
        if module_info.ispkg:
            modules.extend(_shephard_modules(module))
        else:
            modules.append(module)
    return modules


def _functions_defined_in(module):
    """
    Returns a {qualified name : function} dictionary of every function and 
    method (including properties) written in the passed module.
    """
    functions = {}

    for obj in vars(module).values():

        if inspect.isfunction(obj) and obj.__module__ == module.__name__:
            functions[obj.__qualname__] = obj

        if inspect.isclass(obj) and obj.__module__ == module.__name__:
            for member in vars(obj).values():
                if isinstance(member, property):
                    candidates = [member.fget, member.fset, member.fdel]
                elif isinstance(member, (staticmethod, classmethod)):
                    candidates = [member.__func__]
                else:
                    candidates = [member]
                for candidate in candidates:

                    # note we only want what was written in the class body. 
                    # Python itself adds functions to some classes (e.g. as of
                    # 3.14 a TypedDict is given a generated __annotate__)
                    if inspect.isfunction(candidate) and candidate.__qualname__.startswith(obj.__qualname__ + '.'):
                        functions[candidate.__qualname__] = candidate

    return functions


def test_every_function_is_annotated():

    # SHEPHARD ships a py.typed marker, which tells type checkers the package
    # is annotated. Running mypy is the real check (it is configured in
    # pyproject.toml), but mypy is not needed to run the tests, so this 
    # catches a function added without annotations
    missing = []
    checked = []

    for module in _shephard_modules(shephard):
        for (name, function) in _functions_defined_in(module).items():
            checked.append(f'{module.__name__}.{name}')
            signature = inspect.signature(function)

            for parameter in signature.parameters.values():
                if parameter.name in ('self', 'cls'):
                    continue
                if parameter.annotation is inspect.Parameter.empty:
                    missing.append(f'{module.__name__}.{name}: parameter [{parameter.name}]')

            if signature.return_annotation is inspect.Signature.empty:
                missing.append(f'{module.__name__}.{name}: return type')

    # make sure the search itself is working, by looking for a function, a 
    # method, a property and a function in a sub-package
    for expected in ['shephard.get_data',
                     'shephard.proteome.Proteome.add_protein',
                     'shephard.protein.Protein.sequence',
                     'shephard.interfaces.si_tracks.write_tracks',
                     'shephard.apis.uniprot.annotate_proteome_with_uniprot',
                     'shephard.tools.domain_tools.build_domains_from_track_values']:
        assert expected in checked

    assert missing == []
