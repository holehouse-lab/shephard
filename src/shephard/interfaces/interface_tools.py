"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (alex.holehouse@wustl.edu, g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

import os
from collections.abc import Iterable
from typing import Any, TypeAlias, TypeVar

from shephard.exceptions import InterfaceException, print_warning
from shephard.general_utilities import SHEPHARD_FILE_COMMENT_CHARACTER

# type of the objects held by the collection passed to as_list(), so the list
# that comes back is known to hold the same kind of object
_T = TypeVar('_T')

# an annotation dictionary, as read from a SHEPHARD file and as taken by the
# add_*_from_dictionary() functions: maps a unique_ID to a list of
# per-annotation dictionaries (one per Domain, Site, Track etc.)
AnnotationDictionary: TypeAlias = dict[str, list[dict[str, Any]]]

# magic numbers used to recognise common non-text files that people
# accidentally pass to the SHEPHARD readers, so we can give a useful
# error message rather than a UnicodeDecodeError
_GZIP_MAGIC = b'\x1f\x8b'
_ZIP_MAGIC = b'PK\x03\x04'


## ------------------------------------------------------------------------
##
def read_lines(filename: str | os.PathLike[str], function_name: str) -> list[str]:
    """
    Function that validates and then reads a SHEPHARD input file, returning
    its contents as a list of lines. All of the ``si_*`` readers go through
    this function so that file-level problems are caught up front and
    reported as an InterfaceException with an informative error message,
    rather than surfacing as an assortment of raw Python errors.

    Specifically, this function checks that:

    * ``filename`` is a string or path-like object;
    * the file exists and is a regular file (not a directory);
    * the file is not gzip-compressed or a zip archive (e.g. an Excel
      ``.xlsx`` workbook), neither of which can be read as text;
    * the file can be decoded as UTF-8 text.

    Files are read as UTF-8, and a leading byte-order mark (BOM), which
    spreadsheet programs such as Excel often add when saving text files,
    is removed. Without this, the BOM would be glued onto the first
    unique_ID in the file, which would then silently fail to match any
    protein.

    Parameters
    -----------
    filename : str or os.PathLike
        Name of the file to read.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    Returns
    ---------
    list of str
        Every line in the file, including line endings.

    Raises
    ---------
    InterfaceException
        If the file cannot be found, is not a regular file, is compressed,
        or cannot be read as UTF-8 text.

    """

    check_input_file(filename, function_name)

    try:
        with open(filename, 'r', encoding='utf-8-sig') as fh:
            # the utf-8-sig codec only removes a byte-order mark from the 
            # very start of the file, but a file built by joining others 
            # together (e.g. with cat) has one at the start of each of the 
            # original files, where it would be glued onto a unique_ID
            return [line.lstrip('\ufeff') for line in fh.readlines()]

    except UnicodeDecodeError as e:
        raise InterfaceException(f'{function_name}: the file [{filename}] could not be read as UTF-8 text ({e}). SHEPHARD files must be plain UTF-8 (or ASCII) text; if this file came from a spreadsheet program please re-save it as UTF-8 tab-separated text') from e

    except OSError as e:
        raise InterfaceException(f'{function_name}: unable to read the file [{filename}] ({e})') from e


## ------------------------------------------------------------------------
##
def check_input_file(filename: str | os.PathLike[str], function_name: str, exception: type[Exception] = InterfaceException) -> None:
    """
    Function that checks a file passed to one of the SHEPHARD readers can
    actually be read as a text file, so that a bad filename fails 
    immediately with an informative error message. This is used by 
    read_lines() (and so by all the si_* readers) and by the FASTA readers
    in shephard.apis.fasta.

    Specifically, this function checks that:

    * ``filename`` is a string or path-like object;
    * the file exists and is a regular file (not a directory);
    * the file is not gzip-compressed or a zip archive (e.g. an Excel
      ``.xlsx`` workbook), neither of which can be read as text.

    Parameters
    -----------
    filename : str or os.PathLike
        Name of the file to check.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    exception : Exception subclass (default = InterfaceException)
        Exception raised if the file is not valid.

    Returns
    ---------
    None
        No return value, but raises the passed exception if the file is
        not valid.

    """

    if not isinstance(filename, (str, os.PathLike)):
        raise exception(f'{function_name}: filename must be a string (or path-like object), but got an object of type [{type(filename).__name__}]')

    if not os.path.exists(filename):
        raise exception(f'{function_name}: the file [{filename}] does not exist')

    if not os.path.isfile(filename):
        raise exception(f'{function_name}: [{filename}] is not a regular file (is it a directory?)')

    # peek at the first few bytes so we can catch compressed files
    try:
        with open(filename, 'rb') as fh:
            magic = fh.read(4)
    except OSError as e:
        raise exception(f'{function_name}: unable to read the file [{filename}] ({e})') from e

    if magic[:2] == _GZIP_MAGIC:
        raise exception(f'{function_name}: the file [{filename}] appears to be gzip-compressed. SHEPHARD reads plain text files, so please decompress it first (e.g. gunzip {filename})')

    if magic == _ZIP_MAGIC:
        raise exception(f'{function_name}: the file [{filename}] appears to be a zip archive (for example an Excel .xlsx workbook). SHEPHARD reads plain text files, so please save or export it as tab-separated text')


## ------------------------------------------------------------------------
##
def check_output_file(filename: str | os.PathLike[str], function_name: str, exception: type[Exception] = InterfaceException) -> None:
    """
    Function that checks a filename passed to one of the SHEPHARD writers
    points somewhere we can actually write to, so that a bad path fails
    immediately with an informative InterfaceException.

    Parameters
    -----------
    filename : str or os.PathLike
        Name of the file that will be written.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    exception : Exception subclass (default = InterfaceException)
        Exception raised if the filename is not valid.

    Returns
    ---------
    None
        No return value, but raises the passed exception if the filename
        is not a string/path-like object, is empty, is an existing 
        directory, sits in a directory that does not exist, or cannot be 
        written to.

    """

    if not isinstance(filename, (str, os.PathLike)):
        raise exception(f'{function_name}: filename must be a string (or path-like object), but got an object of type [{type(filename).__name__}]')

    if len(os.fspath(filename)) == 0:
        raise exception(f'{function_name}: filename cannot be an empty string')

    if os.path.isdir(filename):
        raise exception(f'{function_name}: cannot write to [{filename}] because it is a directory')

    parent = os.path.dirname(os.path.abspath(filename))
    if not os.path.isdir(parent):
        raise exception(f'{function_name}: cannot write to [{filename}] because the directory [{parent}] does not exist')

    # a new file needs a writable directory, and an existing one must itself
    # be writable
    if os.path.exists(filename):
        if not os.access(filename, os.W_OK):
            raise exception(f'{function_name}: cannot write to [{filename}] because the file is not writable')
    elif not os.access(parent, os.W_OK):
        raise exception(f'{function_name}: cannot write to [{filename}] because the directory [{parent}] is not writable')


## ------------------------------------------------------------------------
##
def validate_delimiter(delimiter: str, function_name: str, reserve_colon: bool = True) -> None:
    """
    Function that checks a field delimiter is usable.

    The delimiter must be a non-empty string that does not contain a newline
    character. For files that can carry ``key:value`` attributes (Domains,
    Sites, Proteins and Protein attributes files) the colon is reserved for
    splitting attributes and so cannot appear in the delimiter; Tracks files
    carry no attributes, so there the colon is allowed.

    Parameters
    -----------
    delimiter : str
        Delimiter to be checked.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    reserve_colon : bool (default = True)
        If True, a delimiter containing ``:`` is rejected.

    Returns
    ---------
    None
        No return value, but raises an InterfaceException if the delimiter
        is not valid.

    """

    if not isinstance(delimiter, str) or len(delimiter) == 0:
        raise InterfaceException(f'{function_name}: delimiter must be a non-empty string, but got [{delimiter!r}]')

    if '\n' in delimiter or '\r' in delimiter:
        raise InterfaceException(f'{function_name}: delimiter cannot contain a newline character')

    if reserve_colon and ':' in delimiter:
        raise InterfaceException(f'{function_name}: cannot use a delimiter containing ":" because the colon is reserved for separating attribute key:value pairs')


## ------------------------------------------------------------------------
##
def split_line(line: str, delimiter: str) -> list[str]:
    """
    Function that splits a line from a SHEPHARD file into its fields.

    Trailing whitespace is removed from the line before splitting, and any 
    empty fields at the END of the line are dropped. Leading whitespace is 
    NOT removed, because with a whitespace delimiter (e.g. the default tab) 
    it is an empty first field; removing it would shift every column one 
    to the left, so a line with no unique_ID would be read with its second 
    column as the unique_ID. The latter
    matters because spreadsheet programs pad short rows with trailing
    delimiters when exporting ragged data (e.g. a Domains file where only
    some lines have attributes), which would otherwise leave empty fields
    that cannot be parsed. Empty fields in the middle of a line are left in
    place, so they are still reported as an error rather than silently
    shifting the columns.

    Parameters
    -----------
    line : str
        A single line from a SHEPHARD file

    delimiter : str
        The field delimiter

    Returns
    ---------
    list of str
        The fields in the line. Note fields are not individually stripped.
        A line that holds nothing but delimiters (e.g. a blank row in a
        spreadsheet export) returns an empty list.

    """

    sline = line.rstrip().split(delimiter)

    while len(sline) > 0 and sline[-1].strip() == '':
        sline.pop()

    return sline


## ------------------------------------------------------------------------
##
def warn_if_nothing_matched(n_unmatched: int, n_matched: int, filename: str | os.PathLike[str], verbose: bool) -> None:
    """
    Function that prints a warning if a SHEPHARD file contained annotation
    lines but none of them matched a protein in the Proteome being
    annotated. This is almost always a sign that the unique_IDs in the file
    do not match those in the Proteome (e.g. 'P12345' vs. 'sp|P12345|...'),
    and without a warning the read silently does nothing.

    Parameters
    -----------
    n_unmatched : int
        Number of lines skipped because their unique_ID was not in the
        Proteome.

    n_matched : int
        Number of lines whose unique_ID was in the Proteome.

    filename : str
        Name of the file that was read (used in the warning).

    verbose : bool
        If False no warning is printed.

    Returns
    ---------
    None

    """
    if verbose and n_matched == 0 and n_unmatched > 0:
        print_warning(f'None of the {n_unmatched} annotation line(s) in [{filename}] had a unique_ID that matched a protein in the Proteome, so nothing was added. Check that the unique_IDs in the file match those used in the Proteome.')


## ------------------------------------------------------------------------
##
def parse_float(field: str) -> float:
    """
    Function that converts a field from a SHEPHARD file into a float.

    This is float() with one difference: Python lets digits be grouped with
    underscores (so float('0_5') is 5.0 and float('1_000') is 1000.0). That
    is Python syntax rather than a way anyone writes a number in a data 
    file, so here it is treated as malformed. Non-finite values (nan and 
    inf) are parsed as they always have been.

    Parameters
    -----------
    field : str
        The field to convert. Leading and trailing whitespace is ignored.

    Returns
    ---------
    float
        The value of the field.

    Raises
    ---------
    InterfaceException
        If the field cannot be read as a number.

    """

    field = field.strip()

    if '_' in field:
        raise InterfaceException(f'could not convert [{field}] to a number')

    try:
        return float(field)
    except ValueError:
        raise InterfaceException(f'could not convert [{field}] to a number') from None


## ------------------------------------------------------------------------
##
def as_list(values: Iterable[_T], function_name: str, description: str) -> list[_T]:
    """
    Function that takes the collection of objects passed to one of the 
    ``write_*_from_list()`` functions and returns it as a list.

    The writers pass over the collection more than once (once to check 
    every object, and once to write), so a generator has to be converted
    to a list first; otherwise the check uses the generator up and an 
    empty file is written. A single object (rather than a list of them) 
    is the most likely mistake, so that raises an informative error.

    Parameters
    -----------
    values : list, tuple or other iterable
        The collection to convert.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    description : str
        What the collection should hold (e.g. 'Domain objects'), used in 
        any error message.

    Returns
    ---------
    list
        The objects in the collection.

    Raises
    ---------
    InterfaceException
        If values is a string or is not iterable.

    """

    if isinstance(values, (str, bytes)):
        raise InterfaceException(f'{function_name}: expected a list of {description}, but got an object of type [{type(values).__name__}]')

    try:
        return list(values)
    except TypeError:
        raise InterfaceException(f'{function_name}: expected a list of {description}, but got an object of type [{type(values).__name__}]') from None


## ------------------------------------------------------------------------
##
def check_annotation_dictionary(dictionary: AnnotationDictionary, required_keys: list[str], function_name: str) -> None:
    """
    Function that checks an annotation dictionary (as used by the
    ``add_*_from_dictionary()`` functions, i.e. a dictionary mapping
    unique_IDs to a list of per-annotation dictionaries) is correctly
    structured, so that malformed input raises an informative
    InterfaceException rather than a raw KeyError/TypeError part of the
    way through annotating a Proteome.

    Parameters
    -----------
    dictionary : dict
        Dictionary to be checked.

    required_keys : list of str
        Keys that every per-annotation dictionary must have.

    function_name : str
        Name of the calling function, which is included in any error
        message to make debugging easier.

    Returns
    ---------
    None
        No return value, but raises an InterfaceException if the dictionary
        is malformed.

    """

    if not isinstance(dictionary, dict):
        raise InterfaceException(f'{function_name}: expected a dictionary mapping unique_IDs to a list of annotation dictionaries, but got an object of type [{type(dictionary).__name__}]')

    for unique_ID, entries in dictionary.items():

        if not isinstance(entries, (list, tuple)):
            raise InterfaceException(f'{function_name}: the entry for unique_ID [{unique_ID}] must be a list of dictionaries, but got an object of type [{type(entries).__name__}]')

        for entry in entries:
            if not isinstance(entry, dict):
                raise InterfaceException(f'{function_name}: the entry for unique_ID [{unique_ID}] must be a list of dictionaries, but it contains an object of type [{type(entry).__name__}]')

            missing = [k for k in required_keys if k not in entry]
            if len(missing) > 0:
                raise InterfaceException(f'{function_name}: an entry for unique_ID [{unique_ID}] is missing the required key(s) {missing}. Entry is:\n{entry}')

            attributes = entry.get('attributes', None)
            if attributes is not None and not isinstance(attributes, dict):
                raise InterfaceException(f'{function_name}: the attributes for an entry for unique_ID [{unique_ID}] must be a dictionary (or None), but got an object of type [{type(attributes).__name__}]. Entry is:\n{entry}')


## ------------------------------------------------------------------------
##
def check_protein(p: object, function_name: str) -> None:
    """
    Function that takes takes in some object and tests if its a Protein
    object (or not). If yes returns None, but if no raise an exception with 
    an error message that includes the name of the parent function that is 
    calling this validation function

    Parameters
    --------------
    p : Protein object 
        Unknown object that will be tested to see if it's a Protein object
        or not

    function_name : string
        Passed string that makes it easy for the user to debug which function 
        has failed

    Returns
    ---------
    None
        No returns but the function will raise an exception if the passed object 
        is not a Protein object
    

    """
    # imported here to avoid a circular import (protein imports the interfaces)
    from shephard.protein import Protein
    if isinstance(p, Protein):
        return None
    else:
        raise InterfaceException(f'First argument passed to function {function_name} was not a Protein object')


## ------------------------------------------------------------------------
##
def check_proteome(p: object, function_name: str) -> None:
    """
    Function that takes takes in some object and tests if its a Proteome
    object (or not). If yes returns None, but if no raise an exception with 
    an error message that includes the name of the parent function that is 
    calling this validation function

    Parameters
    --------------
    p : Proteome object 
        Unknown object that will be tested to see if it's a Proteome object
        or not

    function_name : string
        Passed string that makes it easy for the user to debug which function 
        has failed

    Returns
    ---------
    None
        No returns but the function will raise an exception if the passed object 
        is not a Proteome object
    

    """
    # imported here to avoid a circular import (protein imports the interfaces)
    from shephard.proteome import Proteome
    if isinstance(p, Proteome):
        return None
    else:
        raise InterfaceException(f'First argument passed to function {function_name} was not a Proteome object')

## ------------------------------------------------------------------------
##
def check_domain(d: object, function_name: str) -> None:
    """
    Function that takes takes in some object and tests if its a Domain
    object (or not). If yes returns None, but if no raise an exception with 
    an error message that includes the name of the parent function that is 
    calling this validation function

    Parameters
    --------------
    d : Domain object 
        Unknown object that will be tested to see if it's a Domain object
        or not

    function_name : string
        Passed string that makes it easy for the user to debug which function 
        has failed

    Returns
    ---------
    None
        No returns but the function will raise an exception if the passed object 
        is not a Domain object
    

    """
    # imported here to avoid a circular import (protein imports the interfaces)
    from shephard.domain import Domain
    if isinstance(d, Domain):
        return None
    else:
        raise InterfaceException(f'First argument passed to function {function_name} was not a Domain object')


## ------------------------------------------------------------------------
##
def check_track(t: object, function_name: str) -> None:
    """
    Function that takes takes in some object and tests if its a Track
    object (or not). If yes returns None, but if no raise an exception with 
    an error message that includes the name of the parent function that is 
    calling this validation function

    Parameters
    --------------
    t : Track object 
        Unknown object that will be tested to see if it's a Track object
        or not

    function_name : string
        Passed string that makes it easy for the user to debug which function 
        has failed

    Returns
    ---------
    None
        No returns but the function will raise an exception if the passed object 
        is not a Track object
    

    """
    # imported here to avoid a circular import (protein imports the interfaces)
    from shephard.track import Track
    if isinstance(t, Track):
        return None
    else:
        raise InterfaceException(f'First argument passed to function {function_name} was not a track object')


## ------------------------------------------------------------------------
##
def check_site(s: object, function_name: str) -> None:
    """
    Function that takes takes in some object and tests if its a Site
    object (or not). If yes returns None, but if no raise an exception with 
    an error message that includes the name of the parent function that is 
    calling this validation function

    Parameters
    --------------
    s : Site object 
        Unknown object that will be tested to see if it's a Site object
        or not

    function_name : string
        Passed string that makes it easy for the user to debug which function 
        has failed

    Returns
    ---------
    None
        No returns but the function will raise an exception if the passed object 
        is not a Site object
    

    """
    # imported here to avoid a circular import (protein imports the interfaces)
    from shephard.site import Site
    if isinstance(s, Site):
        return None
    else:
        raise InterfaceException(f'First argument passed to function {function_name} was not a site object')
    


## ------------------------------------------------------------------------
##
def full_clean_string(instring: object, delimiter: str = '\t') -> str:
    r"""
    Wrapper function that takes in a string (or a variable that can be
    cast to a string) and ensure it contains neither the delimiter nor colon
    characters. This is used for attribute KEYS, where either would render
    a SHEPHARD file invalid (attribute values may contain colons, since the
    readers split each key:value pair on the first colon, so values are 
    only cleaned with clean_string()).

    This function actually calls `clean_string()` twice with parameters to
    replace ':' and the delimiter characters.

    Parameters
    -----------
    instring : {str, str-castable}
        String (or string castable) variable to be checked

    delimiter : str (default = '\\t')
        Character (or characters) that will be used to separate fields in the
        file being written. Note that if a writer is using a non-default
        delimiter this MUST be passed, else the resulting file cannot be read
        back in.

    Returns
    ---------
    str
        Returns a string which will be essentially identical to the input
        string but cleaned up to remove delimiter and colon characters.

    """

    s = clean_string(instring, delimiter)
    s = clean_string(s, ':', '-')
    return s



## ------------------------------------------------------------------------
##
def clean_string(instring: object, delimiter: str = '\t', replace_char: str = ' ') -> str:
    r"""
    Function that takes in a variable  that is to be written to a SHEPHARD 
    complient file and ensures it has no delimiter characters in it. This 
    avoids the scenario where - for example - your protein name has a 
    tab in it which introduces a new field into the SHEPHARD data file.

    In general, we assume instring will be a string (str). However, if it
    is not this function also casts it to a string, so that does not need
    to be done prior to a variable being passed in.

    Furthermore, we'd generally recommend any string that will be written
    out as a user-inputable string to a SHEPHARD file be passed through
    this

    If such delimiter characters are found they're replaced by a replace_char,
    which by default is just a space. If the delimiter itself appears in
    replace_char (e.g. a space-delimited file) an underscore is used
    instead, since otherwise the replacement would be a no-op.

    Newline and carriage-return characters are also always replaced, since
    a newline inside a field would split one record across two lines.

    Parameters
    ---------------
    instring : str
        String (or string castable) variable to be checked

    delimiter : str, default='\\t'
        Character or string that we do NOT want to find in the string

    replace_char : str, default=' '
        Character or string that, if a delimiter is found, will 
        replace the  delimiter

    Returns
    ---------
    str
        Returns a string which will be essentially identical to the input 
        string but cleaned up to remove any bad delimiters if they exist.
        

    """

    if type(instring) is not str:
        instring = str(instring)

    # a newline anywhere in a field breaks the one-record-per-line format
    instring = instring.replace('\r\n', ' ').replace('\n', ' ').replace('\r', ' ')

    # an empty delimiter would make str.replace() insert replace_char between
    # every character, so there is nothing to clean
    if len(delimiter) == 0:
        return instring

    if delimiter in replace_char:
        replace_char = '_'

    return instring.replace(delimiter, replace_char)



## ------------------------------------------------------------------------
##
def parse_key_value_pairs(split_line: list[str], filename: str | os.PathLike[str], linecount: int, line: str) -> dict[str, str]:
    """
    Helper function for parsing input files that have attributes (for 
    Domains and Sites).

    The function takes in a list of key-value pairs (where key-values
    are split by a ':' symbol) and returns a parsed dictionary. Note
    that values will always be strings.

    Each entry is split on the FIRST colon only, so values may themselves
    contain colons (e.g. ``url:https://www.uniprot.org``). Empty entries
    (e.g. from trailing delimiters) are ignored, while an entry with no
    colon or with an empty key raises an InterfaceException. If the same
    key appears more than once the last value is kept.

    Parameters
    -------------
    split_line : list of strings
        Each string in the list should have the format <KEY> : <VALUE> 

    filename : string
        Name of the file the calling function is parsing. Only used when 
        raising an exception.

    linecount : int
        Current line number the file processing is on. Only used when 
        raising an exception.

    line : string
        Full line that the file processing is on. Again, only used when
        raising an exception

    Returns
    ---------
    dict
        Dictionary of attribute key-value pairs (both strings).

    """

    attributes = {}

    for entry in split_line:

        if not isinstance(entry, str):
            raise InterfaceException(f'Failed parsing key-value pairs in file [{filename}] on line [{linecount}]: [{entry!r}] is not a string... line printed below:\n{line}')

        # skip empty fields
        if len(entry.strip()) == 0:
            continue

        # note we split on the first colon only, so a value that itself
        # contains a colon (e.g. a URL) is preserved rather than truncated
        k, sep, v = entry.partition(':')
        k = k.strip()

        if sep == '':
            raise InterfaceException(f'Failed parsing key-value pairs in file [{filename}] on line [{linecount}]: entry [{entry.strip()}] has no ":" separating a key from a value... line printed below:\n{line}')

        if len(k) == 0:
            raise InterfaceException(f'Failed parsing key-value pairs in file [{filename}] on line [{linecount}]: entry [{entry.strip()}] has an empty key... line printed below:\n{line}')

        attributes[k] = v.strip()

    return attributes


## ------------------------------------------------------------------------
##
def is_comment_line(line: str) -> bool:
    """
    Function that checks if a line should be skipped because it's a comment 
    line or not.

    Parameters
    -------------
    line : str
        A line from an input file

    Returns
    -----------
    bool
        If the line starts with a '#' character then the function returns
        True, else returns False


    """
    line = line.strip()

    # treat blank lines like comment lines so they are skipped by callers
    # (rather than triggering an IndexError on line[0])
    if len(line) == 0:
        return True

    if line[0] == SHEPHARD_FILE_COMMENT_CHARACTER:
        return True

    return False
        

            
