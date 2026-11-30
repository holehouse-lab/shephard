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
from typing import Any, TYPE_CHECKING, TypeAlias

from shephard.exceptions import InterfaceException
from . import interface_tools
from shephard.exceptions import ProteinException
import shephard.exceptions as shephard_exceptions

if TYPE_CHECKING:
    from shephard.protein import Protein
    from shephard.proteome import Proteome

MAX_BAD_COUNT  = 10

# a protein attributes dictionary as read from a SHEPHARD Protein attributes
# file: maps a unique_ID to a list of attribute dictionaries (one per line in
# the file), where both the attribute names and values are strings
ParsedProteinAttributesDictionary: TypeAlias = dict[str, list[dict[str, str]]]

# a protein attributes dictionary as taken by the functions that add or write
# protein attributes: maps a unique_ID to EITHER a list of attribute
# dictionaries (as above, but the values can be anything) OR a single
# attribute dictionary
ProteinAttributesDictionary: TypeAlias = dict[str, list[dict[str, Any]]] | dict[str, dict[str, Any]]

class _ProteinAttributesInterface:

    """
    Class whose sole purpose is to encapsulate and then store
    parsed Protein Attribute files. This is a hidden class and is not 
    accessible outside of this file
    
    """

    def __init__(self, filename: str | os.PathLike[str], delimiter: str = '\t', skip_bad: bool = True, preauthorized_uids: Iterable[str] | None = None) -> None:
        r"""
        Expect files of the followin format:

        Unique_ID, key1:value1, key2:value2, ..., keyn:valuen


        Parameters
        ----------------
        
        filename : str
            Name of the shephard domains file to read


        Other Parameters
        ----------------

        delimiter : str (default = '\\t')
            String used as a delimiter on the input file. 

        skip_bad : bool (default = True)
            Flag that means if bad lines (lines that trigger an exception) 
            are encountered the code will just skip them. By default this is 
            true, which adds a certain robustness to file parsing, but could 
            also hide errors. Note that if lines are skipped a warning will be 
            printed (regardless of verbose flag). Note also that no more
            than MAX_BAD_COUNT (10) bad lines will be skipped - if more
            than this many bad lines are found an InterfaceException is
            raised even when skip_bad is True.
            Default = True

        preauthorized_uids : list of str (default = None)
            List of unique_IDs that are expected to have relevant protein attributes
            If None then all protein attributes are parsed. Avoids parsing
            lines that are not needed into the interface objects.

        """

        bad_count = 0

        # number of lines skipped because their unique_ID was not preauthorized
        # (used to warn when a file matches nothing in the Proteome)
        self.n_unmatched: int = 0

        # number of lines whose unique_ID WAS preauthorized, whether or not
        # the rest of the line could then be parsed
        self.n_matched: int = 0

        interface_tools.validate_delimiter(delimiter, 'reading a protein attributes file')

        content = interface_tools.read_lines(filename, 'reading a protein attributes file')

        # convert the preauthorized uids to a set for faster lookup
        if preauthorized_uids is not None:
            preauthorized_uids = set(preauthorized_uids)
            
        ID2ADs: ParsedProteinAttributesDictionary={}

        linecount=0
        for line in content:

            linecount = linecount + 1

            # skip comment lines
            if interface_tools.is_comment_line(line):
                continue

            sline = interface_tools.split_line(line, delimiter)

            # a line holding nothing but delimiters (e.g. a blank row in a
            # spreadsheet export) is a blank line
            if len(sline) == 0:
                continue

            # try
            try:
                unique_ID = sline[0].strip()
                
                if len(unique_ID) == 0:
                    raise InterfaceException('unique_ID (column 1) is empty')

                # check if UID associated with this line is found in the
                # preauthorized list. If  not then skip this line
                if preauthorized_uids is not None and unique_ID not in preauthorized_uids:
                    self.n_unmatched = self.n_unmatched + 1
                    continue

                self.n_matched = self.n_matched + 1
                
                # if some key/value pairs were included then parse these out one at a
                # time. Note this sits INSIDE the try/except so a malformed attribute
                # is covered by skip_bad in the same way as any other parsing error
                attributes = {}
                if len(sline) > 1:
                    attributes = interface_tools.parse_key_value_pairs(sline[1:], filename, linecount, line)
                else:
                    # skip over empty entries
                    continue

            except Exception as e:

                msg = f'Failed parsing file [{filename}] on line [{linecount}].\n\nException raised: {str(e)}\n\nline printed below:\n{line}'

                # should update this to also display the actual error...
                if skip_bad and bad_count < MAX_BAD_COUNT:
                    bad_count = bad_count + 1
                    shephard_exceptions.print_warning(msg + f"\nSkipping this line (count {bad_count} of {MAX_BAD_COUNT} ...)")

                    continue
                else:
                    raise InterfaceException(msg)

            if unique_ID in ID2ADs:
                ID2ADs[unique_ID].append(attributes)
            else:
                ID2ADs[unique_ID] = [attributes]

        self.data: ParsedProteinAttributesDictionary = ID2ADs



##############################################
##                                          ##
##     PUBLIC FACING FUNCTIONS BELOW        ##
##                                          ##
##############################################

## ------------------------------------------------------------------------
##
def add_protein_attributes_from_file(proteome: Proteome,
                                     filename: str | os.PathLike[str],
                                     delimiter: str = '\t',
                                     return_dictionary: bool = False,
                                     safe: bool = True,
                                     skip_bad: bool = True,
                                     verbose: bool = True) -> ParsedProteinAttributesDictionary | None:
    r"""
    Function that takes a correctly formatted 'protein attributes' file and 
    reads all attributes into the proteins in the passed proteome.

    The function expects protein attribute files to have the following 
    format:

    One protein defined per line (although the same protein can appear 
    multiple times)

    >>> Unique_ID, key1:value1, key2:value2, ..., keyn:valuen

    A couple of key points here:

    - The default delimiter is tabs ('\\t') but this can be changed with 
      the delimiter argument

    - Key value must be separated by a ':', as a result any delimiter 
      (other than ':') can be used, but ':' is reserved for this role
      
    Parameters
    ----------
    proteome : Proteome Object
        Proteome object to which attributes will be added.

    filename : str
        Name of the shephard protein attributes file to read.

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file. 

    return_dictionary : bool (default = False)
        If set to True, this function will return the protein_attributes 
        dictionary and will NOT add that dictionary to the proteome - 
        i.e. the function basically becomes a parser for SHEPHARD-compliant        
        protein_attributes files. Note that only lines whose unique_ID 
        matches a protein in the passed Proteome are included in the
        dictionary.

    safe : bool (default = True)
        If set to True then any exceptions raised during the 
        protein_attribute-adding process are acted on. If set to False, 
        exceptions simply mean the protein_attribute in question is skipped.         
        Note if set to False, pre-existing protein_attributes with the same 
        name would be silently overwritten (although this is not consider an 
        error), while overwriting will trigger an exception if safe=True.
        
        The only reason protein attribute addition could fail is if the 
        attribute already exists, so this is effectively a flag to define 
        if pre-existing attributes should be overwritten (False) or not 
        (True).

    skip_bad : bool (default = True)
        Flag that means if bad lines (lines that trigger an exception) are 
        encountered the code will just skip them. By default this is true, 
        which adds a certain robustness to file parsing, but could also hide 
        errors. Note that if lines are skipped a warning will be printed 
        (regardless of verbose flag). Note also that no more than
        MAX_BAD_COUNT (10) bad lines will be skipped - if more than this
        many bad lines are found an InterfaceException is raised even
        when skip_bad is True.skip_bad exclusively influences the 
        file-reading part of the process.
        
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding attributes, and if none of the lines in the file match a
        protein in the Proteome.

    Returns
    ----------- 
    None or dict
        If return_dictionary is set to False (default) then this function 
        has no return value, but the protein_attributes are added to the 
        Proteome object passed as the first argument. If return_dictionary
        is set to True the function returns the parsed protein attributes
        dictionary without adding the newly-read protein_attributes to the 
        proteome.

    """

    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_attributes_from_file (si_protein_attributes)')

    # next read in the file
    protein_attribute_interface = _ProteinAttributesInterface(filename, 
                                                              delimiter=delimiter,
                                                              skip_bad=skip_bad,
                                                              preauthorized_uids=proteome.proteins)

    interface_tools.warn_if_nothing_matched(protein_attribute_interface.n_unmatched, protein_attribute_interface.n_matched, filename, verbose)

    if return_dictionary:
        return protein_attribute_interface.data


    # finally add the domains from the dictionary generated by the ProteinAttributesInterface parser
    add_protein_attributes_from_dictionary(proteome, 
                                           protein_attribute_interface.data, 
                                           safe=safe,
                                           verbose=verbose)

    # explicit, because the function returns a dictionary when return_dictionary
    # is True
    return None



## ------------------------------------------------------------------------
##
def add_protein_attributes_from_dictionary(proteome: Proteome, protein_attribute_dictionary: ProteinAttributesDictionary, safe: bool = True, verbose: bool = True) -> None:
    r"""
    Function that takes a correctly formatted protein_atttribute dictionary
    and will add those attributes to the proteins in the Proteome.
    
    protein attribute dictionaries are key-value pairs, where the key is a 
    unique ID and the value is a list of dictionaries. For each sub-dictionary, 
    the key-value pair reflects the attribute key-value pairing.

    Parameters
    ----------
    proteome : Proteome Object
        Proteome object to which attributes will be added

    protein_attribute_dictionary : dict
        Dictionary that defines protein attributes. This is slightly 
        confusing, but the keys for this dictionary is a unique 
        protein IDs and the values is a list of dictionaries. Each of 
        THOSE sub-dictionaries has one (or more) key:value pairs that 
        define key:value pairs that will be associated with the protein 
        of interest. For convenience, a value may also be a single 
        attribute dictionary rather than a list of them.

    safe : boolean (default = True)
        If set to True then any exceptions raised during the process of 
        adding a protein_attribute are further raised. If set to False, 
        exceptions simply mean the protein_attribute in question is skipped.         
        Note if set to False, pre-existing protein_attributes with the same 
        name would be silently overwritten (although this is not consider an 
        error), while overwriting will trigger an exception if safe=True.
        Default = True
        
        The only reason protein attribute addition could fail is if the 
        attribute already exists, so this is effectively a flag to define 
        if pre-existing attributes should be overwritten (False) or not 
        (True).
    
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding attributes.

    Returns
    -----------
    None
        No return value, but attributes are added to proteins in the Proteome 
        object passed as the first argument
    """

    # check first argument is a Proteome
    interface_tools.check_proteome(proteome, 'add_protein_attributes_from_dictionary (si_protein_attributes)')

    if not isinstance(protein_attribute_dictionary, dict):
        raise InterfaceException(f'add_protein_attributes_from_dictionary (si_protein_attributes): expected a dictionary mapping unique_IDs to a list of attribute dictionaries, but got an object of type [{type(protein_attribute_dictionary).__name__}]')

    # normalize each entry to a list of attribute dictionaries. The file parser
    # returns a LIST per unique_ID but a hand-built dictionary will often map
    # to a single dictionary; we accept both (as the writer already does).
    # Note we do this up-front so malformed input fails before anything is added
    normalized: dict[str, list[dict[str, Any]]] = {}
    for unique_ID, entries in protein_attribute_dictionary.items():
        if isinstance(entries, dict):
            entries = [entries]

        if not isinstance(entries, (list, tuple)) or not all(isinstance(AD, dict) for AD in entries):
            raise InterfaceException(f'add_protein_attributes_from_dictionary (si_protein_attributes): the entry for unique_ID [{unique_ID}] must be an attribute dictionary or a list of attribute dictionaries')

        normalized[unique_ID] = entries
    
    # iterate the (typically smaller) dictionary rather than every protein
    # in the proteome; protein() is an O(1) dict lookup
    # the attributes added by this call, so they can be removed again if a 
    # later attribute cannot be added (see below)
    added_attributes: list[tuple[Protein, str]] = []

    for unique_ID in normalized:

        protein = proteome.protein(unique_ID, safe=False)
        if protein is None:
            continue

        # note here each AD is its own dictionary
        for AD in normalized[unique_ID]:

            # for each attribute-key
            for k in AD:

                # get the value
                v = AD[k]

                try:
                    protein.add_attribute(k, v, safe=safe)
                    added_attributes.append((protein, k))
                except ProteinException as e:
                    msg=f'- skipping attribute entry on protein {protein.unique_ID} (key: {k}) '
                    if safe:

                        # remove the attributes this call has already added, so an
                        # attribute that cannot be added part-way through does not
                        # leave the Proteome half-annotated. With safe=True no 
                        # existing attribute can have been over-written
                        for (annotated_protein, attribute_name) in added_attributes:
                            annotated_protein.remove_attribute(attribute_name)

                        msg=f'- unable to add attribute entry on protein {protein.unique_ID} (key: {k}) (no attributes were added)'
                        shephard_exceptions.print_and_raise_error(msg, e)
                    else:
                        if verbose:
                            shephard_exceptions.print_warning(f'{msg}: {e}')
                        continue




## ------------------------------------------------------------------------
##
def write_protein_attributes(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t') -> None:
    r"""
    Function that writes out protein attributes to file in a standardized 
    format. Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.
    
    Parameters
    -----------
    proteome :  Proteome object
        Proteome object from which the protein attributes will be extracted

    filename : str
        Filename that will be used to write the new protein attributes file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\t', which is recommended to maintain compliance 
        with default `add_protein_attributes_from_file()` function.        
        
    Returns
    --------
    None
        No return type, but generates a new file with the complete set 
        of protein attributes from this proteome written to disk.
        
    """

    interface_tools.check_proteome(proteome, 'write_protein_attributes (si_protein_attributes)')
    interface_tools.validate_delimiter(delimiter, 'write_protein_attributes (si_protein_attributes)')
    interface_tools.check_output_file(filename, 'write_protein_attributes (si_protein_attributes)')

    with open(filename, 'w', encoding='utf-8') as fh:
        for protein in proteome:
            if len(protein.attributes) > 0:

                line = interface_tools.clean_string(protein.unique_ID, delimiter)

                for k in protein.attributes:

                    atrbt = interface_tools.clean_string(protein.attribute(k), delimiter)
                    key   = interface_tools.full_clean_string(k, delimiter)

                    line = line + delimiter +  f"{key}:{atrbt}"

                line = line + "\n"

                fh.write(line)


## ------------------------------------------------------------------------
##
def write_protein_attributes_from_dictionary(protein_attribute_dictionary: ProteinAttributesDictionary, filename: str | os.PathLike[str], delimiter: str = '\t') -> None:
    r"""
    Function that writes out protein attributes to file in a standardized 
    format. Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.
    
    Parameters
    -----------
    protein_attribute_dictionary :  dictionary
        Dictionary in which the protein unique_IDs are keys. Values can be
        either a single dictionary of attribute key:value pairs, or a list
        of such dictionaries (which is the format returned by
        add_protein_attributes_from_file() when return_dictionary=True). If
        a list is passed the dictionaries are merged, with later entries
        taking precedence.

    filename : str
        Filename that will be used to write the new protein attributes file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\t', which is recommended to maintain compliance 
        with default `add_protein_attributes_from_file()` function.        
        
    Returns
    --------
    None
        No return type, but generates a new file with the complete set 
        of protein attributes from this proteome written to disk.
    """

    if not isinstance(protein_attribute_dictionary, dict):
        raise InterfaceException(f'write_protein_attributes_from_dictionary (si_protein_attributes): expected a dictionary mapping unique_IDs to attribute dictionaries, but got an object of type [{type(protein_attribute_dictionary).__name__}]')

    interface_tools.validate_delimiter(delimiter, 'write_protein_attributes_from_dictionary (si_protein_attributes)')
    interface_tools.check_output_file(filename, 'write_protein_attributes_from_dictionary (si_protein_attributes)')

    # the file parser returns a LIST of attribute dictionaries per unique_ID,
    # while hand-built dictionaries typically map to a single dictionary, so
    # we accept both here. Note we merge everything BEFORE opening the file,
    # so malformed input does not leave a half-written file behind
    merged: dict[str, dict[str, Any]] = {}
    for protein, local_attributes in protein_attribute_dictionary.items():

        if isinstance(local_attributes, dict):
            merged_attributes = local_attributes
        elif isinstance(local_attributes, (list, tuple)) and all(isinstance(entry, dict) for entry in local_attributes):
            merged_attributes = {}
            for entry in local_attributes:
                merged_attributes.update(entry)
        else:
            raise InterfaceException(f'write_protein_attributes_from_dictionary (si_protein_attributes): the entry for unique_ID [{protein}] must be an attribute dictionary or a list of attribute dictionaries')

        merged[protein] = merged_attributes

    with open(filename, 'w', encoding='utf-8') as fh:

        for protein, merged_attributes in merged.items():

            if len(merged_attributes) > 0:

                line = interface_tools.clean_string(protein, delimiter)

                for k,v in merged_attributes.items():

                    atrbt = interface_tools.clean_string(v, delimiter)
                    key   = interface_tools.full_clean_string(k, delimiter)

                    line = line + delimiter +  f"{key}:{atrbt}"

                line = line + "\n"

                fh.write(line)
