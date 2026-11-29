"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

import re
from collections.abc import Callable
from typing import Any, cast

import protfasta
from shephard.proteome import Proteome
from shephard.exceptions import APIException, print_warning
from shephard.interfaces import interface_tools

SHEPHARD_ATTRIBUTE_SPLITTER='SHPRD_ATTRIBUTES='

# characters that would break the '|'-delimited SHEPHARD FASTA header if they
# appeared in a unique_ID, and their percent-encoded equivalents. Note '%' 
# itself must be encoded first (and decoded last) so the encoding is reversible
_UID_ENCODING = [('%', '%25'), ('|', '%7C'), ('\t', '%09'), ('\n', '%0A'), ('\r', '%0D')]
_UID_DECODING = {v: k for k, v in _UID_ENCODING}
_UID_DECODE_RE = re.compile('|'.join(re.escape(v) for _, v in _UID_ENCODING))


## ------------------------------------------------------------------------
##
def __encode_unique_ID(unique_ID: str) -> str:
    """
    Internal function that percent-encodes the handful of characters that
    cannot appear in a unique_ID written into a SHEPHARD FASTA header (the
    '|' field separator, whitespace control characters, and '%' itself), so
    unique_IDs such as 'sp|P12345|NAME_HUMAN' round-trip. Any other 
    characters are left untouched.

    Parameters
    -----------
    unique_ID : str
        unique_ID to be encoded

    Returns
    ---------
    str
        Encoded unique_ID

    """
    for (char, code) in _UID_ENCODING:
        unique_ID = unique_ID.replace(char, code)
    return unique_ID


## ------------------------------------------------------------------------
##
def __decode_unique_ID(unique_ID: str) -> str:
    """
    Internal function that reverses __encode_unique_ID(). 

    Parameters
    -----------
    unique_ID : str
        unique_ID read from a SHEPHARD FASTA header

    Returns
    ---------
    str
        Decoded unique_ID

    """
    return _UID_DECODE_RE.sub(lambda m: _UID_DECODING[m.group(0)], unique_ID)


## ------------------------------------------------------------------------
##
def __read_fasta(filename: str, invalid_sequence_action: str, function_name: str) -> dict[str, str]:
    """
    Internal function that validates a FASTA file and reads it with 
    protfasta, re-raising any protfasta error as an APIException (so that
    ``except ShephardException`` catches it) and warning if the file 
    contained no sequences.

    Parameters
    -----------
    filename : str
        FASTA file to read

    invalid_sequence_action : str
        Passed to protfasta.read_fasta()

    function_name : str
        Name of the calling function (used in error messages)

    Returns
    ---------
    dict
        Dictionary mapping FASTA headers to sequences

    """
    interface_tools.check_input_file(filename, function_name, exception=APIException)

    try:
        # protfasta.read_fasta() returns a dictionary unless return_list=True is
        # passed (when it returns a list), so the cast tells the type checker
        # which of the two we have here
        fasta_dictionary = cast(dict[str, str], protfasta.read_fasta(filename, invalid_sequence_action=invalid_sequence_action))
    except protfasta.ProtfastaException as e:
        raise APIException(f'{function_name}: unable to read the FASTA file [{filename}]:\n{e}') from e
    except UnicodeDecodeError as e:
        raise APIException(f'{function_name}: the file [{filename}] could not be read as text ({e}). Is this really a FASTA file?') from e

    if len(fasta_dictionary) == 0:
        print_warning(f'{function_name}: no sequences were found in the FASTA file [{filename}]')

    return fasta_dictionary


## ------------------------------------------------------------------------
##
def __check_proteome(proteome: Proteome | None, function_name: str) -> None:
    """
    Internal function that checks the optional proteome argument is either
    None or a Proteome.

    Parameters
    -----------
    proteome : Proteome or None
        Object to check

    function_name : str
        Name of the calling function (used in error messages)

    Returns
    ---------
    None

    """
    if proteome is not None and not isinstance(proteome, Proteome):
        raise APIException(f'{function_name}: the proteome argument must be a Proteome (or None), but got an object of type [{type(proteome).__name__}]')


## ------------------------------------------------------------------------
##
def fasta_to_proteome(filename: str,
                      proteome: Proteome | None = None,
                      build_unique_ID: Callable[[str], str] | None = None,
                      build_attributes: Callable[[str], dict[str, Any] | None] | None = None,
                      use_header_as_unique_ID: bool = False,
                      force_overwrite: bool = False,
                      invalid_sequence_action: str = 'fail') -> Proteome:
    """
    Stand alone function that allows the user to build a Proteome from a 
    standard FASTA file, or add sequences in a FASTA file to an existing 
    Proteome.

    This function can be used to read additional sequences into an existing
    Proteome object, or create a new Proteome object from a FASTA file. 
    In addition, some control over how invalid sequences should be dealt 
    with are defined by the invalid_sequence_action flag.
    
    The input filename must be a FASTA file without duplicate headers. If 
    the file has duplicate headers and these have to be further processed 
    we suggest using the protfasta (https://protfasta.readthedocs.io/) 
    package to parse through the FASTA file first creating a santizied 
    input FASTA.

    The FASTA file is parsed into a set of proteins, each of which has (1) 
    a unique ID, (2) a name, (3) a sequence, and (4) optionally, a 
    dictionary of attributes.

    The protein name is defined as the full FASTA header, and the 
    sequence based on the FASTA record sequence. Sequence validation is
    also provided at the point of file-parsing. The unique ID and 
    attributes are discused below.
            
    Each protein in a Proteome must have a unique_ID associated with it. 
    There are three ways a FASTA file can be used to generate a unique ID:

        1. By using the FASTA header as a unique ID, although this fails
           if there are non-unique FASTA headers.


        2. By parsing the FASTA header, to extract out a unique ID. For 
           example, FASTA files generated by other databases often include
           unique identifiers in a structured way, which could be extracted
           in a consistent manner for every FASTA record.

        3. By incrementing an automatically unique ID, removing any 
           dependence on the FASTA header itself.

    These options can be selected using the flags provided in the function 
    signature. Note that if both using the FASTA header directly and parsing
    the FASTA header are selected an exception will be raised as only one
    of these two can be requested simultaneously.

    By default, a numerically unique value is used. Note that if your are
    reading FASTA files generated by UniProt, we recommend the api.uniprot
    functions instead of the more generic api.fasta functions.

    To build protein attributes, this can in principle be parsed out of the 
    FASTA header by providing a build_attributes() function. However, we 
    would in general suggest that the better way to do this would be annotate
    a Proteome with attribibutes and the same those using the associated
    interfaces.si_protein_attributes functionality.    
    
    
    Parameters
    ------------

    filename : string
        Name of the FASTA file we're going to parse in. 

    proteome : Proteome (default = None)
        If a Proteome object is provided the FASTA file will be read and 
        added to the existing proteome, whereas if set to None a new 
        Proteome will be generated.        

    build_unique_ID : funct (default = None)
        This parameter allows a user-defined function that is used to 
        convert the FASTA header to a (hopefully) unique string. This can 
        be useful if the FASTA header is well structured and includes 
        a specific, useful unique ID that can be used as the unique_ID.

        Specifically, the build_unique_ID function should take in the 
        a str (a FASTA header) and return a string which will be used
        as a unique ID. If this function raises an exception (for example
        because a header is not in the expected format) an APIException
        naming the offending header is raised.
        
    build_attributes : funct (default = None)
        This parameter allows a user-defined function that allows 
        meta-information from the FASTA header to be converted into 
        protein attributes. Specifically, build_attributes should be a 
        function which takes in the FASTA header as a string and returns 
        a dictionary (or None) where key:value pairs are assigned as protein 
        attributes. This can be useful if the FASTA header is well-structured. 
    
    use_header_as_unique_ID : bool (default = False)
        If this flag is set to true, it means the unique_ID is set to the FASTA 
        file header. If non-unique headers are found this will trigger an 
        exception.

    force_overwrite : bool (default  = False)
        If this flag is set to true  and we encounter a unique_ID that is 
        already in the proteome the newer value overwrites the older one. 
        This is mostly useful if you are adding in a file with known 
        duplicate entries OR combining multiple FASTA files where you know 
        there's some duplications. Important - if we're building unique IDs
        based on numerical record indices then EVERY FASTA entry will be given 
        a unique_ID (meaning force_overwrite is irrelevant in this case).
        If force_overwrite is False and a duplicate unique_ID is found, an 
        exception is raised and NO proteins from the file are added.

    invalid_sequence_action : str (default = 'fail')
        Selector which defines the behaviour if a sequence with a non-
        standard amino acid is encountered. Valid options and their meaning
        are listed below:

            * ``ignore``  - invalid sequences are completely ignored.

            * ``fail``    - invalid sequence cause parsing to fail and throw an exception.
                            
            * ``remove`` -  invalid sequences are removed.

            * ``convert`` - invalid residues are converted to valid residues.
                            
            * ``convert-ignore`` - invalid sequences are converted to valid sequences and any remaining invalid residues are ignored.

            * ``convert-remove`` - invalid sequences are converted to valid sequences and any that still contain invalid residues are removed.

        
    Returns 
    --------
    Proteome
        Returns an initialized Proteome object 

    Raises
    --------
    APIException
        If the file does not exist or cannot be read as a FASTA file, if
        protfasta rejects the file (e.g. duplicate headers or invalid 
        residues with invalid_sequence_action='fail'), or if the 
        build_unique_ID / build_attributes functions fail.
    
    """

    # parameter sanity checking. Note we test truthiness rather than 'is True'
    # so (e.g.) use_header_as_unique_ID=1 behaves as expected
    use_header_as_unique_ID = bool(use_header_as_unique_ID)
    if use_header_as_unique_ID and build_unique_ID is not None:
        raise APIException('Cannot simultaneously set use_header_as_unique_ID = True and build_unique_ID to not None')

    __check_proteome(proteome, 'fasta_to_proteome')
        
    # read in the fasta file using protfasta
    fasta_dictionary = __read_fasta(filename, invalid_sequence_action, 'fasta_to_proteome')

    # extract the keys (FASTA headers) and initialize the record_index (internal
    # numbering used for construction. Also initialize the proteom_dict, which is
    # a dictionary of protein entries we passed to Proteome.
    record_index  = 0

    # IF we're adding to a new proteome this bit of code sets the record_index to the largest new integer
    # such that we can add multiple proteomes in succession and we'll get a proteome where there are numerically
    # contigous unique_IDs.  Note we only do this if we'll be using the record_index
    if proteome is not None and build_unique_ID is None and not use_header_as_unique_ID:
        numeric_record_ids = []
        for uid in proteome.proteins:
            try:
                numeric_record_ids.append(int(uid))
            except ValueError:
                pass
        if len(numeric_record_ids) > 0:
            record_index = max(numeric_record_ids)+1

    # initialize the empty list
    proteome_list = []

    # for each entry
    for k in fasta_dictionary:

        # create a key-value pair where 
        #   key = the unique record_index (this is only used for internal structure
        #         within this function to assure we never overwrite in this dictionary
        #
        #  value = a four-position list where the positions reflect the following
        #        [0] = amino acid sequence
        #        [1] = name (this can be anything)
        #        [2] = unique_ID - this should be a unique identifier that can be used
        #              to cross-reference this entry to other data. If extrat_unique_ID
        #              is passed we try to use this 
        #        [3] = attribute dictionary (we set this to None)
        
        
        # get unique_ID. Note we wrap the user's function so a header that does
        # not have the expected structure gives an error naming that header
        if build_unique_ID:
            try:
                unique_ID = build_unique_ID(k)
            except Exception as e:
                raise APIException(f'fasta_to_proteome: build_unique_ID() failed on the FASTA header [{k}] in file [{filename}] ({type(e).__name__}: {e})') from e

            if unique_ID is None or len(str(unique_ID).strip()) == 0:
                raise APIException(f'fasta_to_proteome: build_unique_ID() returned an empty unique_ID [{unique_ID!r}] for the FASTA header [{k}] in file [{filename}]')

            unique_ID = str(unique_ID)

        elif use_header_as_unique_ID:
            unique_ID = k
        else:
            unique_ID = str(record_index)
        
        # build an attributes dictionary using the user-provided custom function
        if build_attributes:
            try:
                attributes = build_attributes(k)
            except Exception as e:
                raise APIException(f'fasta_to_proteome: build_attributes() failed on the FASTA header [{k}] in file [{filename}] ({type(e).__name__}: {e})') from e

            if attributes is not None and not isinstance(attributes, dict):
                raise APIException(f'fasta_to_proteome: build_attributes() must return a dictionary (or None), but returned an object of type [{type(attributes).__name__}] for the FASTA header [{k}]')
        else:
            attributes = {}
            
        # now create an input dictionary orbject
        newdict: dict[str, Any] = {}
        newdict['sequence'] = str(fasta_dictionary[k])
        newdict['name'] = k
        newdict['unique_ID'] = unique_ID
        newdict['attributes'] = attributes

        proteome_list.append(newdict)

        record_index = record_index + 1
        
    # finally if a proteome was provided then 
    if proteome is not None:
        proteome.add_proteins(proteome_list, force_overwrite=force_overwrite)
        return proteome
    else:
        # no proteome provided so build a new proteome and return it    
        return Proteome(proteome_list, force_overwrite=force_overwrite)



## ------------------------------------------------------------------------
##
def shephard_fasta_to_proteome(filename: str,
                              proteome: Proteome | None = None,
                              force_overwrite: bool = False,
                              invalid_sequence_action: str = 'fail') -> Proteome:
                              
    """
    Stand alone function that allows the user to build a proteome 
    from a FASTA file generated by SHEPHARD (using the proteome_to_fasta() 
    function. When SHEPHARD generates a FASTA file it uses a general 
    convention for encoding the unique ID, protein name, and attributes.

    Specifically, the FASTA header has the form::

        >SHPRD|<UNIQUE_ID>|<PROTEIN_NAME> SHPRD_ATTRIBUTES=\t<NAME_1>=<VALUE_1>\t<NAME_2>=<VALUE_2>

    where the attributes block (everything from SHPRD_ATTRIBUTES= onwards)
    is only present if the file was written with 
    include_attributes_in_header=True, and an arbitrary number of 
    name=value attribute pairs are separated by tab characters. Note that
    attribute values are always read back in as strings.

    Any '|', '%', tab or newline characters in the unique_ID are 
    percent-encoded when the file is written (e.g. '|' is written as %7C)
    and decoded when it is read, so unique_IDs such as 
    'sp|P12345|NAME_HUMAN' round-trip correctly.

    WARNING: The support for protein attributes in FASTA files is included
    mainly for easy sharing of FASTA files that are usable outside of 
    SHEPHARD. We recommend using interfaces.si_protein_attributes functions
    for dealing with Protein attributes.


    Parameters
    ------------

    filename : str
        Name of the FASTA file we're going to parse in. 
        
    proteome : Proteome (default = None)
        If a Proteome object is provided the FASTA file will be read and 
        added to the existing proteome, whereas if set to None a new 
        Proteome will be generated.

    force_overwrite : bool (default  = False)
        If this flag is set to true  and we encounter a unique_ID that is 
        already in the proteome the newer value overwrites the older one. 
        This is mostly useful if you are combining multiple FASTA files 
        where you know there's some duplications. If force_overwrite is 
        False and a duplicate unique_ID is found, an exception is raised 
        and NO proteins from the file are added.

    invalid_sequence_action : str (default = 'fail')
        Selector which defines the behaviour if a sequence with a non-
        standard amino acid is encountered. Valid options and their meaning
        are listed below:

            * ``ignore``  - invalid sequences are completely ignored.

            * ``fail``    - invalid sequence cause parsing to fail and throw an exception.
                            
            * ``remove`` -  invalid sequences are removed.

            * ``convert`` - invalid residues are converted to valid residues.
                            
            * ``convert-ignore`` - invalid sequences are converted to valid sequences and any remaining invalid residues are ignored.

            * ``convert-remove`` - invalid sequences are converted to valid sequences and any that still contain invalid residues are removed.
                                   
                                   
    Returns 
    --------
    Proteome Object
        Returns an initialized Proteome object 

    Raises
    --------
    APIException
        If the file does not exist or cannot be read as a FASTA file, or if
        any header is not a valid SHEPHARD FASTA header.
    
    """

    __check_proteome(proteome, 'shephard_fasta_to_proteome')
        
    # read in the fasta file using protfasta
    fasta_dictionary = __read_fasta(filename, invalid_sequence_action, 'shephard_fasta_to_proteome')

    # initialize the empty list
    proteome_list = []

    # for each entry    
    for k in fasta_dictionary:
        
        # because we know what the header format will be we can be definitive about extracting the relevant information
        fasta_split = k.split('|')

        # ENSURE EVERY single line is a valid 
        if fasta_split[0] != "SHPRD" or len(fasta_split) < 3:
            raise APIException(f'Trying to parse a FASTA file that is expected to be SHEPHARD generated but formatting does not comply [on entry {k} in file {filename}]')
        
        # extract out 
        try:
            # get the unique ID (which is percent-encoded on write so it can
            # safely contain '|')
            unique_ID = __decode_unique_ID(fasta_split[1])

            if len(unique_ID.strip()) == 0:
                raise APIException(f'Empty unique_ID in SHEPHARD FASTA header [on entry {k} in file {filename}]')

            # then take everything after the unique_ID
            # (note only the FIRST marker splits the name from the attributes)
            tmp = "|".join(fasta_split[2:])
            attributes_string = tmp.split(SHEPHARD_ATTRIBUTE_SPLITTER, 1)

            # note the rstrip() - the writer separates the name from the attribute
            # block with a space, and without stripping it the name picks up a
            # trailing space every time it round-trips through a FASTA file
            name = attributes_string[0].rstrip()
        except IndexError:
            raise APIException(f'Trying to parse a FASTA file that is expected to be SHEPHARD generated but formatting does not comply [on entry {k} in file {filename}]')

        attributes_dict = {}

        if len(attributes_string) > 1:            
            attributes_string_s = attributes_string[1].split('\t')

            for a in attributes_string_s:

                # the writer emits a leading tab after SHPRD_ATTRIBUTES=
                # so skip empty tokens rather than creating a spurious
                # '' : '' attribute
                a = a.strip()
                if a == '':
                    continue

                # partition on the first '=' so attribute values that
                # themselves contain '=' are preserved, and the value is
                # the value (not a duplicate of the key)
                local_k, sep, local_v = a.partition('=')

                if sep == '' or len(local_k.strip()) == 0:
                    raise APIException(f'Malformed attribute [{a}] in SHEPHARD FASTA header (attributes must be written as name=value) [on entry {k} in file {filename}]')

                attributes_dict[local_k.strip()] = local_v.strip()
                                        
        # now create an protein dictionary object and populate!
        newdict: dict[str, Any] = {}
        newdict['sequence'] = str(fasta_dictionary[k])
        newdict['name'] = name
        newdict['unique_ID'] = unique_ID
        newdict['attributes'] = attributes_dict

        proteome_list.append(newdict)
        
    # finally if a proteome was provided then 
    if proteome is not None:
        proteome.add_proteins(proteome_list, force_overwrite=force_overwrite)
        return proteome
    else:
        # no proteome provided so build a new proteome and return it    
        return Proteome(proteome_list, force_overwrite=force_overwrite)


## ------------------------------------------------------------------------
##
def proteome_to_fasta(filename: str, proteome: Proteome, include_attributes_in_header: bool = False) -> None:
    """
    Stand alone function that allows the user to write a SHEPHARD-specific 
    FASTA file from a Proteome object.

    WARNING: The support for protein attributes in FASTA files is included
    mainly for easy sharing of FASTA files that are usable outside of 
    SHEPHARD. We recommend using interfaces.si_protein_attributes functions
    for dealing with Protein attributes.

    Parameters
    ------------
    filename : str
        Name of the FASTA file we're going to write to. We will automatically 
        overwrite a file if it's there, so be careful! Note that no extension 
        is added in part because FASTA files can be .f/.fa/.fasta. 
        Recommended a .fasta file extension.

    proteome : Proteome
        The proteome object that will be written to disk
        
    include_attributes_in_header : bool (default = False)
        Flag which if set to true means each Protein's attributes will be 
        included in the FASTA header. We generally do not recommend this 
        other than times when sharing annotated FASTA files outside of a 
        SHEPHARD ecosystem would be useful. Note that attribute values are
        converted to strings, tab and newline characters in attribute names 
        and values are replaced with spaces, and '=' characters in attribute
        names are replaced with '-', since otherwise the header could not
        be read back in.

    Returns
    -----------
    None
        No return object but a new file will be written

    Raises
    -----------
    APIException
        If proteome is not a Proteome, if the output file cannot be written,
        or if any protein has an empty sequence (checked before the file is
        opened, so an existing file is never left half-written).

    """

    if not isinstance(proteome, Proteome):
        raise APIException(f'proteome_to_fasta: the proteome argument must be a Proteome, but got an object of type [{type(proteome).__name__}]')

    interface_tools.check_output_file(filename, 'proteome_to_fasta', exception=APIException)

    def _clean(x: Any) -> str:
        # newlines would split the header across lines and tabs separate
        # attributes, so neither can appear in a header field
        return str(x).replace('\r\n', ' ').replace('\n', ' ').replace('\r', ' ').replace('\t', ' ')

    # build output list with or without the unique_ID 
    outlist = []
    for protein in proteome:

        if len(protein.sequence) == 0:
            raise APIException(f'proteome_to_fasta: protein [{protein.unique_ID}] has an empty sequence, which cannot be written to a FASTA file')

        # this is where we define the FASTA header. Note the unique_ID is 
        # percent-encoded so it can safely contain '|' (e.g. a full UniProt
        # header used as a unique_ID)
        # the reader finds the attributes by looking for the marker, so a 
        # name that contains it would be read back as a (truncated) name and
        # a set of attributes
        if SHEPHARD_ATTRIBUTE_SPLITTER in _clean(protein.name):
            raise APIException(f'proteome_to_fasta: the name of protein [{protein.unique_ID}] contains [{SHEPHARD_ATTRIBUTE_SPLITTER}], which SHEPHARD uses to mark the start of the attributes in a FASTA header, so the file could not be read back in')

        fasta_header = f"SHPRD|{__encode_unique_ID(protein.unique_ID)}|{_clean(protein.name)}"
            
        # this is where we append the FASTA header with attributes    
        if include_attributes_in_header:

            fasta_header = fasta_header + " " + SHEPHARD_ATTRIBUTE_SPLITTER

            # attribute names as they will be written, used to catch two 
            # names that end up the same once cleaned (e.g. 'a=b' and 'a-b')
            written_names: dict[str, str] = {}
            
            for k in protein.attributes:
                
                # these lines ensure there are no tabs or newlines in the 
                # attribute names or values (and no '=' in the names) before
                # we append them to the header, ensuring that IF we want to 
                # read the fasta header info back in to attributes we can be 
                # confident that hidden characters won't mess things up!
                k_fixed = _clean(k).replace('=', '-')
                i_fixed = _clean(protein.attribute(k))

                # each of these would be read back in as something other 
                # than what was written (or not at all), so fail now rather 
                # than writing a file that silently loses attributes
                if len(k_fixed.strip()) == 0:
                    raise APIException(f'proteome_to_fasta: protein [{protein.unique_ID}] has an attribute with an empty name, which cannot be written to a FASTA header')

                if k_fixed in written_names:
                    raise APIException(f'proteome_to_fasta: attributes [{written_names[k_fixed]}] and [{k}] of protein [{protein.unique_ID}] would both be written to the FASTA header as [{k_fixed}], so one would be lost')

                if SHEPHARD_ATTRIBUTE_SPLITTER in k_fixed or SHEPHARD_ATTRIBUTE_SPLITTER in i_fixed:
                    raise APIException(f'proteome_to_fasta: attribute [{k}] of protein [{protein.unique_ID}] contains [{SHEPHARD_ATTRIBUTE_SPLITTER}], which SHEPHARD uses to mark the start of the attributes in a FASTA header, so the file could not be read back in')

                written_names[k_fixed] = k
                
                fasta_header = fasta_header + '\t' + f"{k_fixed}={i_fixed}"
            
        outlist.append([fasta_header, protein.sequence])
        
    # use the protfasta library to write the file to disk
    try:
        protfasta.write_fasta(outlist, filename, linelength=80)
    except (protfasta.ProtfastaException, OSError) as e:
        raise APIException(f'proteome_to_fasta: unable to write the FASTA file [{filename}]:\n{e}') from e
                


