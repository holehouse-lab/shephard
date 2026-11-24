"""
SHEPHARD test suite : defensive file input/output in the interfaces (si_*)

These tests cover the checks every SHEPHARD reader and writer now performs
on its input, so that a bad file, filename, delimiter or dictionary fails
with an informative InterfaceException rather than a raw Python error (or,
worse, silently doing the wrong thing). Specifically:

  * missing files, directories, non-string filenames, gzip/zip archives and
    non-UTF-8 files are all rejected with an InterfaceException
  * a UTF-8 byte-order mark (as written by Excel) no longer silently drops
    the first line of a file
  * attribute values may contain colons (e.g. URLs) without being truncated,
    while attributes with no colon or an empty key are rejected
  * trailing empty fields (as written by spreadsheet programs for ragged
    rows) are tolerated
  * empty unique_IDs, domain types, site types and track names are rejected
  * invalid delimiters are rejected on both read and write, and free-text
    fields that contain the delimiter (or a newline) are cleaned on write so
    every file SHEPHARD writes can be read back in
  * a warning is printed if none of the lines in a file match the Proteome
  * malformed annotation dictionaries raise an InterfaceException up front

Holehouse Lab - Washington University in St. Louis
"""

import gzip
import zipfile

import pytest

from shephard.proteome import Proteome
from shephard.exceptions import InterfaceException, ShephardException
from shephard.interfaces import (si_domains, si_sites, si_tracks,
                                 si_proteins, si_protein_attributes,
                                 interface_tools)

SEQ = 'MKKKPEEEAAAKKKPEEE'


def _proteome():
    return Proteome([{'sequence': SEQ, 'name': 'p1', 'unique_ID': 'p1', 'attributes': {}},
                     {'sequence': 'MAAAAAAAAA', 'name': 'p2', 'unique_ID': 'p2', 'attributes': {}}])


def _write(path, text, encoding='utf-8'):
    with open(path, 'w', encoding=encoding) as fh:
        fh.write(text)
    return str(path)


# the five file readers, each as a callable taking (proteome, filename)
READERS = {
    'domains': lambda P, fn: si_domains.add_domains_from_file(P, fn),
    'domain_attributes': lambda P, fn: si_domains.add_domain_attributes_from_file(P, fn),
    'sites': lambda P, fn: si_sites.add_sites_from_file(P, fn),
    'tracks': lambda P, fn: si_tracks.add_tracks_from_file(P, fn, 'values'),
    'protein_attributes': lambda P, fn: si_protein_attributes.add_protein_attributes_from_file(P, fn),
    'proteins': lambda P, fn: si_proteins.add_proteins_from_file(Proteome(), fn),
}


# ===========================================================================
# file-level validation
# ===========================================================================
@pytest.mark.parametrize('reader', READERS.values(), ids=READERS.keys())
def test_missing_file_raises_interface_exception(reader, tmp_path):
    with pytest.raises(InterfaceException, match='does not exist'):
        reader(_proteome(), str(tmp_path / 'no_such_file.tsv'))


@pytest.mark.parametrize('reader', READERS.values(), ids=READERS.keys())
def test_directory_raises_interface_exception(reader, tmp_path):
    with pytest.raises(InterfaceException, match='not a regular file'):
        reader(_proteome(), str(tmp_path))


@pytest.mark.parametrize('reader', READERS.values(), ids=READERS.keys())
def test_non_string_filename_raises_interface_exception(reader):
    with pytest.raises(InterfaceException, match='filename must be a string'):
        reader(_proteome(), None)


@pytest.mark.parametrize('reader', READERS.values(), ids=READERS.keys())
def test_gzip_file_raises_interface_exception(reader, tmp_path):
    fn = str(tmp_path / 'domains.tsv.gz')
    with gzip.open(fn, 'wt') as fh:
        fh.write('p1\t1\t5\tIDR\n')

    with pytest.raises(InterfaceException, match='gzip'):
        reader(_proteome(), fn)


def test_zip_file_raises_interface_exception(tmp_path):
    fn = str(tmp_path / 'domains.xlsx')
    with zipfile.ZipFile(fn, 'w') as zf:
        zf.writestr('sheet.xml', 'p1\t1\t5\tIDR\n')

    with pytest.raises(InterfaceException, match='zip archive'):
        si_domains.add_domains_from_file(_proteome(), fn)


def test_non_utf8_file_raises_interface_exception(tmp_path):
    fn = _write(tmp_path / 'latin1.tsv', 'p1\t1\t5\tIDR\tnote:caf\xe9\n', encoding='latin-1')

    with pytest.raises(InterfaceException, match='UTF-8'):
        si_domains.add_domains_from_file(_proteome(), fn)


def test_pathlib_filename_accepted(tmp_path):
    fn = tmp_path / 'domains.tsv'
    _write(fn, 'p1\t1\t5\tIDR\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn)
    assert len(P.domains) == 1


def test_file_errors_are_shephard_exceptions(tmp_path):
    with pytest.raises(ShephardException):
        si_sites.add_sites_from_file(_proteome(), str(tmp_path / 'nope.tsv'))


# ===========================================================================
# byte-order mark
# ===========================================================================
def test_bom_does_not_drop_first_line(tmp_path):
    # Excel writes a UTF-8 BOM, which previously became part of the first
    # unique_ID so the first line silently failed to match any protein
    fn = _write(tmp_path / 'bom.tsv', 'p1\t1\t5\tIDR\np2\t1\t5\tIDR\n', encoding='utf-8-sig')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn)
    assert len(P.protein('p1').domains) == 1
    assert len(P.protein('p2').domains) == 1


def test_bom_protein_file(tmp_path):
    fn = _write(tmp_path / 'bom.tsv', 'p9\tname\tMKKK\n', encoding='utf-8-sig')

    P = Proteome()
    si_proteins.add_proteins_from_file(P, fn)
    assert 'p9' in P


# ===========================================================================
# attribute parsing
# ===========================================================================
def test_attribute_value_containing_colon_is_preserved(tmp_path):
    fn = _write(tmp_path / 'd.tsv', 'p1\t1\t5\tIDR\turl:https://www.uniprot.org/P12345\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn)
    assert P.domains[0].attribute('url') == 'https://www.uniprot.org/P12345'


def test_attribute_with_no_colon_is_a_bad_line(tmp_path):
    fn = _write(tmp_path / 'd.tsv', 'p1\t1\t5\tIDR\tnotakeyvalue\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn)          # skip_bad=True
    assert len(P.domains) == 0

    with pytest.raises(InterfaceException, match='no ":"'):
        si_domains.add_domains_from_file(_proteome(), fn, skip_bad=False)


def test_attribute_with_empty_key_is_a_bad_line(tmp_path):
    fn = _write(tmp_path / 'd.tsv', 'p1\t1\t5\tIDR\t:value\n')

    with pytest.raises(InterfaceException, match='empty key'):
        si_domains.add_domains_from_file(_proteome(), fn, skip_bad=False)


def test_parse_key_value_pairs_directly():
    out = interface_tools.parse_key_value_pairs(['a:1', ' b : x:y ', '', '  '], 'f', 1, 'line')
    assert out == {'a': '1', 'b': 'x:y'}


# ===========================================================================
# spreadsheet-style trailing delimiters
# ===========================================================================
def test_trailing_empty_fields_tolerated_domains(tmp_path):
    fn = _write(tmp_path / 'd.csv', 'p1,1,5,IDR,,,\np1,6,10,IDR,a:b,\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn, delimiter=',', skip_bad=False)
    assert len(P.domains) == 2


def test_trailing_empty_fields_tolerated_tracks(tmp_path):
    # a shorter protein padded out to the width of a longer one
    vals = ','.join(['1.0'] * 10)
    fn = _write(tmp_path / 't.csv', f'p2,t,{vals},,,,\n')

    P = _proteome()
    si_tracks.add_tracks_from_file(P, fn, 'values', delimiter=',', skip_bad=False)
    assert len(P.protein('p2').track('t').values) == 10


def test_empty_field_mid_track_is_still_an_error(tmp_path):
    vals = ['1.0'] * 10
    vals[4] = ''
    fn = _write(tmp_path / 't.csv', 'p2,t,' + ','.join(vals) + '\n')

    with pytest.raises(InterfaceException):
        si_tracks.add_tracks_from_file(_proteome(), fn, 'values', delimiter=',', skip_bad=False)


# ===========================================================================
# empty required fields
# ===========================================================================
@pytest.mark.parametrize('line,reader', [
    ('p1\t1\t5\t \ta:b\n', lambda P, fn: si_domains.add_domains_from_file(P, fn, skip_bad=False)),
    ('p1\t3\t \tS\t1.0\n', lambda P, fn: si_sites.add_sites_from_file(P, fn, skip_bad=False)),
    ('p2\t \t' + '\t'.join(['1'] * 10) + '\n', lambda P, fn: si_tracks.add_tracks_from_file(P, fn, 'values', skip_bad=False)),
    ('p2\tt\n', lambda P, fn: si_tracks.add_tracks_from_file(P, fn, 'values', skip_bad=False)),
    ('p9\tname\t \ta:b\n', lambda P, fn: si_proteins.add_proteins_from_file(Proteome(), fn, skip_bad=False)),
], ids=['empty_domain_type', 'empty_site_type', 'empty_track_name', 'no_track_values', 'empty_sequence'])
def test_empty_required_field_is_a_bad_line(line, reader, tmp_path):
    fn = _write(tmp_path / 'f.tsv', line)
    with pytest.raises(InterfaceException, match='empty|no track'):
        reader(_proteome(), fn)


# ===========================================================================
# delimiters
# ===========================================================================
@pytest.mark.parametrize('delimiter', ['', ':', 'a:', None, 5, '\n'])
def test_invalid_delimiter_on_read(delimiter, tmp_path):
    fn = _write(tmp_path / 'd.tsv', 'p1\t1\t5\tIDR\n')
    with pytest.raises(InterfaceException, match='delimiter'):
        si_domains.add_domains_from_file(_proteome(), fn, delimiter=delimiter)


def test_colon_delimiter_allowed_for_tracks(tmp_path):
    fn = _write(tmp_path / 't.tsv', 'p2:t:' + ':'.join(['1'] * 10) + '\n')
    P = _proteome()
    si_tracks.add_tracks_from_file(P, fn, 'values', delimiter=':')
    assert P.protein('p2').track('t') is not None


@pytest.mark.parametrize('writer', [
    lambda P, fn, d: si_domains.write_domains(P, fn, delimiter=d),
    lambda P, fn, d: si_sites.write_sites(P, fn, delimiter=d),
    lambda P, fn, d: si_proteins.write_proteins(P, fn, delimiter=d),
    lambda P, fn, d: si_protein_attributes.write_protein_attributes(P, fn, delimiter=d),
], ids=['domains', 'sites', 'proteins', 'protein_attributes'])
def test_colon_delimiter_rejected_on_write(writer, tmp_path):
    # previously these wrote a file that could never be read back in
    with pytest.raises(InterfaceException, match='colon'):
        writer(_proteome(), str(tmp_path / 'out.tsv'), ':')


# ===========================================================================
# writers produce files that can always be read back in
# ===========================================================================
def test_domain_type_containing_delimiter_round_trips(tmp_path):
    P = _proteome()
    P.protein('p1').add_domain(1, 5, 'Zinc finger, C2H2', attributes={'note': 'a, b'})

    fn = str(tmp_path / 'd.csv')
    si_domains.write_domains(P, fn, delimiter=',')

    P2 = _proteome()
    si_domains.add_domains_from_file(P2, fn, delimiter=',', skip_bad=False)
    assert len(P2.domains) == 1
    assert P2.domains[0].start == 1 and P2.domains[0].end == 5


def test_site_fields_containing_delimiter_round_trip(tmp_path):
    P = _proteome()
    P.protein('p1').add_site(3, 'PTM, phospho', symbol='S', value=1.0)

    fn = str(tmp_path / 's.csv')
    si_sites.write_sites(P, fn, delimiter=',')

    P2 = _proteome()
    si_sites.add_sites_from_file(P2, fn, delimiter=',', skip_bad=False)
    assert len(P2.sites) == 1
    assert P2.sites[0].position == 3


def test_track_name_containing_delimiter_round_trips(tmp_path):
    P = _proteome()
    P.protein('p2').add_track('a,b', values=[1.0] * 10)

    fn = str(tmp_path / 't.csv')
    si_tracks.write_tracks(P, fn, 'a,b', delimiter=',')

    P2 = _proteome()
    si_tracks.add_tracks_from_file(P2, fn, 'values', delimiter=',', skip_bad=False)
    assert len(P2.protein('p2').tracks) == 1


def test_newline_in_attribute_does_not_break_file(tmp_path):
    P = _proteome()
    P.protein('p1').add_domain(1, 5, 'IDR', attributes={'note': 'line one\nline two'})
    P.protein('p1').add_domain(6, 10, 'IDR')

    fn = str(tmp_path / 'd.tsv')
    si_domains.write_domains(P, fn)

    with open(fn) as fh:
        assert len(fh.readlines()) == 2

    P2 = _proteome()
    si_domains.add_domains_from_file(P2, fn, skip_bad=False)
    assert len(P2.domains) == 2


def test_space_delimiter_cleans_spaces():
    # replacing a space with a space was previously a silent no-op
    assert interface_tools.full_clean_string('a b', ' ') == 'a_b'


def test_write_all_tracks_separate_files_sanitizes_names(tmp_path):
    P = _proteome()
    P.protein('p2').add_track('disorder/metapredict', values=[1.0] * 10)

    si_tracks.write_all_tracks_separate_files(P, str(tmp_path))
    assert (tmp_path / 'shephard_track_disorder_metapredict.tsv').exists()


def test_write_all_tracks_separate_files_missing_directory(tmp_path):
    with pytest.raises(InterfaceException, match='not an existing directory'):
        si_tracks.write_all_tracks_separate_files(_proteome(), str(tmp_path / 'nope'))


@pytest.mark.parametrize('value_fmt', ['%.3fx', 'abc', None, '%d', '%.3f%.3f'])
def test_bad_value_fmt_raises_interface_exception(value_fmt, tmp_path):
    P = _proteome()
    P.protein('p2').add_track('t', values=[1.0] * 10)
    with pytest.raises(InterfaceException, match='value_fmt'):
        si_tracks.write_tracks(P, str(tmp_path / 't.tsv'), 't', value_fmt=value_fmt)


def test_writer_into_missing_directory(tmp_path):
    with pytest.raises(InterfaceException, match='does not exist'):
        si_domains.write_domains(_proteome(), str(tmp_path / 'nope' / 'd.tsv'))


def test_writer_with_non_proteome(tmp_path):
    with pytest.raises(InterfaceException, match='Proteome'):
        si_sites.write_sites(['not', 'a', 'proteome'], str(tmp_path / 's.tsv'))


def test_write_protein_attributes_from_dictionary_non_string_keys(tmp_path):
    fn = str(tmp_path / 'pa.tsv')
    si_protein_attributes.write_protein_attributes_from_dictionary({1: {'a': 'b'}}, fn)
    with open(fn) as fh:
        assert fh.read() == '1\ta:b\n'


# ===========================================================================
# silent no-op warning
# ===========================================================================
def test_warning_when_nothing_matches(tmp_path, capsys):
    fn = _write(tmp_path / 'd.tsv', 'sp|p1|HUMAN\t1\t5\tIDR\n')

    P = _proteome()
    si_domains.add_domains_from_file(P, fn)
    assert 'None of the 1 annotation line(s)' in capsys.readouterr().out

    # ...but only when verbose
    si_domains.add_domains_from_file(P, fn, verbose=False)
    assert capsys.readouterr().out == ''


def test_no_warning_for_partial_match(tmp_path, capsys):
    fn = _write(tmp_path / 'd.tsv', 'p1\t1\t5\tIDR\nother\t1\t5\tIDR\n')
    si_domains.add_domains_from_file(_proteome(), fn)
    assert 'None of the' not in capsys.readouterr().out


def test_no_warning_for_empty_file(tmp_path, capsys):
    fn = _write(tmp_path / 'd.tsv', '# only a comment\n\n')
    si_domains.add_domains_from_file(_proteome(), fn)
    assert capsys.readouterr().out == ''


# ===========================================================================
# malformed dictionaries
# ===========================================================================
@pytest.mark.parametrize('call', [
    lambda P: si_domains.add_domains_from_dictionary(P, [1, 2]),
    lambda P: si_domains.add_domains_from_dictionary(P, {'p1': {'start': 1, 'end': 5, 'domain_type': 'x'}}),
    lambda P: si_domains.add_domains_from_dictionary(P, {'p1': [{'start': 1}]}),
    lambda P: si_domains.add_domain_attributes_from_dictionary(P, {'p1': [{'start': 1}]}),
    lambda P: si_domains.add_domain_attributes_from_dictionary(P, {'p1': [{'start': 'a', 'end': 5, 'domain_type': 'x'}]}),
    lambda P: si_sites.add_sites_from_dictionary(P, {'p1': [{'position': 1}]}),
    lambda P: si_tracks.add_tracks_from_dictionary(P, {'p1': [{'track_name': 'x'}]}, 'values'),
    lambda P: si_proteins.add_proteins_from_dictionary(P, {'x': {'name': 'n'}}),
    lambda P: si_proteins.add_proteins_from_dictionary(P, ['x']),
    lambda P: si_protein_attributes.add_protein_attributes_from_dictionary(P, {'p1': 'a:b'}),
])
def test_malformed_dictionary_raises_interface_exception(call):
    P = _proteome()
    with pytest.raises(InterfaceException):
        call(P)

    # and nothing was partially added
    assert len(P.domains) == 0 and len(P.sites) == 0


def test_protein_attributes_dictionary_accepts_single_dict():
    # the writer already accepted both shapes; the reader now does too
    P = _proteome()
    si_protein_attributes.add_protein_attributes_from_dictionary(P, {'p1': {'a': 'b'}})
    assert P.protein('p1').attribute('a') == 'b'


def test_domain_attributes_with_none_attributes():
    P = _proteome()
    P.protein('p1').add_domain(1, 5, 'IDR')
    si_domains.add_domain_attributes_from_dictionary(P, {'p1': [{'start': 1, 'end': 5, 'domain_type': 'IDR', 'attributes': None}]})
    assert P.domains[0].attributes == []
