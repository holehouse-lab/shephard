"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (alex.holehouse@wustl.edu, g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

import os
from typing import Any, TYPE_CHECKING, TypeAlias

from shephard.exceptions import InterfaceException
from . import interface_tools
from shephard.exceptions import ProteinException, ProteomeException
import shephard.exceptions as shephard_exceptions

if TYPE_CHECKING:
    from shephard.proteome import Proteome

MAX_BAD_COUNT  = 10

# a proteins dictionary, as read from a SHEPHARD Proteins file and as taken
# by add_proteins_from_dictionary(): maps a unique_ID to a dictionary with
# the keys 'name' (str), 'sequence' (str) and, optionally, 'attributes'
# (a dictionary of attribute name:value pairs)
ProteinsDictionary: TypeAlias = dict[str, dict[str, Any]]

class _ProteinsInterface:

    """
    Class whose sole purpose is to encapsulate and then store
    parsed Proteins files. This is a hidden class and is not 
    accessible outside of this file.
    
    """

    def __init__(self, filename: str | os.PathLike[str], delimiter: str = '\t', skip_bad: bool = True) -> None:
        r"""
        Expect files of the following format:

        Unique_ID, name, sequence, key1:value1, key2:value2, ..., keyn:valuen

        NOTE that each unique_ID can ONLY appear once!

        Parameters
        ----------------
                
        filename : str
            Name of the shephard proteins file to read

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


        """

        bad_count = 0

        interface_tools.validate_delimiter(delimiter, 'reading a proteins file')

        content = interface_tools.read_lines(filename, 'reading a proteins file')

        ID2protein: ProteinsDictionary = {}
        linecount = 0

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
                
                name = sline[1].strip()
                sequence = sline[2].strip()

                if len(sequence) == 0:
                    raise InterfaceException('sequence (column 3) is empty')

                # if some key/value pairs were included then parse these out one at a
                # time. Note this sits INSIDE the try/except so a malformed attribute
                # is covered by skip_bad in the same way as any other parsing error
                attributes = {}
                if len(sline) > 3:
                    attributes = interface_tools.parse_key_value_pairs(sline[3:], filename, linecount, line)

            except Exception as e:
                msg = f'Failed parsing file [{filename}] on line [{linecount}].\n\nException raised: {str(e)}\n\nline printed below:\n{line}'

                # should update this to also display the actual error...
                if skip_bad and bad_count < MAX_BAD_COUNT:
                    bad_count = bad_count + 1
                    shephard_exceptions.print_warning(msg + f"\nSkipping this line (count {bad_count} of {MAX_BAD_COUNT} ...)")                    
                    continue
                else:
                    raise InterfaceException(msg)

            if unique_ID in ID2protein:
                raise InterfaceException(f"Duplicate protein found in the file {filename} (offending UID={unique_ID}). This cannot be skipped")            
            else:
                ID2protein[unique_ID] = {'name':name, 'sequence':sequence, 'attributes':attributes}


        self.data: ProteinsDictionary = ID2protein



##############################################
##                                          ##
##     PUBLIC FACING FUNCTIONS BELOW        ##
##                                          ##
##############################################


## ------------------------------------------------------------------------
##
def add_proteins_from_file(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', return_dictionary: bool = False, safe: bool = True, skip_bad: bool = True, verbose: bool = True) -> ProteinsDictionary | None:
    r"""
    Function that takes a correctly formatted 'protein' file and reads 
    every protein into the passed proteome.

    The function expects protein files to have the following format:

    >>> Unique_ID name sequence key_1:value_1 key_2:value_2 ... key_n:value_n

    One protein defined per line (with NO duplicates allowed - duplicate 
    entries on the file will trigger an un-rescuable error) where key:values 
    are optional and can be between 0 and n.
        
    **A couple of key points here**:

    * The default delimiter is tabs ('\\t') but this can be changed with the delimiter argument
    * Key value must be separated by a ':', as a result any delimiter (other than ':') can be used, but ':' is reserved for this role.
    * If a protein with the UID from the file exists in the passed proteome then this will throw an exception unless safe=False 
          
    Parameters
    ----------
    proteome : Proteome
        Proteome object to which attributes will be added

    filename : str
        Name of the shephard protein attributes file to read

    Other Parameters
    ----------------

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file. 

    return_dictionary : bool (default = False)
        If set to true, this function will return the protein dictionary 
        and will NOT add that dictionary to the proteome - i.e. the function 
        basically becomes a parser for SHEPHARD-compliant protein files. 
        Default = False

    safe : bool (default = True)
        If set to True then any exceptions raised during the protein-adding 
        process are acted on. Specifically this becomes relevant if we wish 
        to overwrite duplicates (or throw an exception on duplicates).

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
        adding attributes.


    Returns
    -----------
    None or dict
        If return_dictionary is set to False (default) then this function 
        has no return value, but the proteins are added to the Proteome 
        object passed as the first argument. If return_dictionary is set 
        to True the function returns the parsed proteins dictionary without
        adding the newly-read proteins to the proteome.
        
    """        
    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_proteins_from_file (si_protein)')

    # next read in the file
    proteins_interface = _ProteinsInterface(filename, 
                                            delimiter=delimiter,
                                            skip_bad=skip_bad)

    if return_dictionary:
        return proteins_interface.data

    # finally add the proteins from the dictionary generated by the ProteinsInterface parser
    add_proteins_from_dictionary(proteome, 
                                 proteins_interface.data, 
                                 safe=safe,
                                 verbose=verbose)

    # explicit, because the function returns a dictionary when return_dictionary
    # is True
    return None



## ------------------------------------------------------------------------
##
def add_proteins_from_dictionary(proteome: Proteome, protein_dictionary: ProteinsDictionary, safe: bool = True, verbose: bool = True) -> None:
    """
    Function that takes a correctly formatted protein dictionary and will 
    add those proteins to the Proteome.

    protein dictionaries are key-value pairs, where the key is a unique 
    ID and the value is itself a dictionary which has the following keys:
    
    * **name** - Protein name (uncontrolled vocabulary, but should be a string)
    * **sequence** - Amino acid sequence for the protein (note that no sanity checking is done here)
    * **attributes** - Dictionary of arbitrary key:value pairings (optional)

    Parameters
    ----------
    proteome : Proteome
        Proteome object to which proteins will be added

    protein_dictionary : dict
        Dictionary that defines proteins. The keys for this dictionary are
        unique protein IDs and the values are dictionaries with the 
        key-value pairs described above.

    safe : bool (default = True)
        If set to True then any exceptions raised during the protein-adding 
        process are raised, including trying to add a protein whose 
        unique_ID is already in the Proteome. If set to False, a protein 
        that cannot be added is skipped, and a protein whose unique_ID is 
        already in the Proteome is silently overwritten.
    
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding proteins.


    Returns
    -----------
    None
        No return value, but proteins are added to the Proteome object 
        passed as the first argument.
            
    """

    # check first argument is a Proteome
    interface_tools.check_proteome(proteome, 'add_proteins_from_dictionary (si_proteins)')

    if not isinstance(protein_dictionary, dict):
        raise InterfaceException(f'add_proteins_from_dictionary (si_proteins): expected a dictionary mapping unique_IDs to protein dictionaries, but got an object of type [{type(protein_dictionary).__name__}]')

    for UID, entry in protein_dictionary.items():
        if not isinstance(entry, dict):
            raise InterfaceException(f'add_proteins_from_dictionary (si_proteins): the entry for unique_ID [{UID}] must be a dictionary, but got an object of type [{type(entry).__name__}]')

        missing = [k for k in ['name', 'sequence'] if k not in entry]
        if len(missing) > 0:
            raise InterfaceException(f'add_proteins_from_dictionary (si_proteins): the entry for unique_ID [{UID}] is missing the required key(s) {missing}')

    if not safe:
        force_overwrite = True
    else:
        force_overwrite = False

    # for each entry in the overall dictionary
    # the proteins added by this call, so they can be removed again if a later
    # protein cannot be added (see below)
    added_unique_IDs: list[str] = []

    for UID in protein_dictionary:
            
        # if attributes are included read these out. Note we expect
        # ats to be a dictionary
        ats = protein_dictionary[UID].get('attributes', None)
                
        s = protein_dictionary[UID]['sequence']

        # note we use the clean_string to remove tab characters from 
        # the name should they exist
        n = interface_tools.clean_string(protein_dictionary[UID]['name'])
            
        try:
            proteome.add_protein(s, n, UID, attributes=ats, force_overwrite=force_overwrite)
            added_unique_IDs.append(UID)
        except (ProteinException, ProteomeException) as e:

            # note str(s), as the sequence may not be a string
            msg=f'- skipping protein {UID} (name = {n}, len={len(str(s))})'
            if safe:

                # remove the proteins this call has already added, so a 
                # protein that cannot be added part-way through does not 
                # leave the Proteome half-populated. With safe=True no 
                # existing protein can have been over-written
                proteome.remove_proteins(added_unique_IDs)

                msg=f'- unable to add protein {UID} (name = {n}, len={len(str(s))}) (no proteins were added)'
                shephard_exceptions.print_and_raise_error(msg, e)
            else:
                if verbose:
                    shephard_exceptions.print_warning(f'{msg}: {e}')
                continue




                
## ------------------------------------------------------------------------
##
def write_proteins(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t') -> None:
    """
    Function that writes out proteins to file in a standardized format.
    Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.

    Writes out files with the format:

    >>> Unique_ID name sequence key_1:value_1 key_2:value_2 ... key_n:value_n

    
    Parameters
    -----------

    proteome : Proteome 
        Proteome object from which the proteins will be extracted from

    filename : str
        Filename that will be used to write the new proteins file


    Other Parameters
    ----------------

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\\t', which is recommended to maintain compliance 
        with default `add_proteins_from_file()` function


    Returns
    --------
    None
        No return type, but generates a new file with every protein in 
        this proteome (and its attributes) written to disk.        

    """

    interface_tools.check_proteome(proteome, 'write_proteins (si_proteins)')
    interface_tools.validate_delimiter(delimiter, 'write_proteins (si_proteins)')
    interface_tools.check_output_file(filename, 'write_proteins (si_proteins)')

    with open(filename, 'w', encoding='utf-8') as fh:
        for protein in proteome:

            uid = interface_tools.clean_string(protein.unique_ID, delimiter=delimiter)
            n = interface_tools.clean_string(protein.name, delimiter=delimiter)
            s = protein.sequence            

            line = uid
            line = line + delimiter + n
            line = line + delimiter + s
            
            if len(protein.attributes) > 0:

                for k in protein.attributes:

                    # note the value is only cleaned of the delimiter (and newlines) -
                    # it may contain colons, since the reader splits each key:value 
                    # pair on the FIRST colon. The key, however, cannot contain a 
                    # colon (or the delimiter), so it is cleaned of both
                    atrbt = interface_tools.clean_string(protein.attribute(k), delimiter)
                    key   = interface_tools.full_clean_string(k, delimiter)

                    line = line + delimiter +  f"{key}:{atrbt}"

                    

            line = line + "\n"

            fh.write(line)
