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

from . import interface_tools
from shephard import general_utilities
from shephard.exceptions import InterfaceException, ProteinException, DomainException
import shephard.exceptions as shephard_exceptions

if TYPE_CHECKING:
    from shephard.domain import Domain
    from shephard.proteome import Proteome

MAX_BAD_COUNT  = 10

# a domains dictionary, as read from a SHEPHARD Domains file and as taken by
# the add_*_from_dictionary() functions: maps a unique_ID to a list of domain
# dictionaries, each with the keys 'start' (int), 'end' (int), 'domain_type'
# (str) and, optionally, 'attributes' (a dictionary of attribute name:value
# pairs)
DomainsDictionary: TypeAlias = dict[str, list[dict[str, Any]]]

class _DomainsInterface:

    """
    Class whose sole purpose is to encapsulate and then store
    parsed Domains files. This is a hidden class and is not 
    accessible outside of this file
    
    """

    def __init__(self, filename: str | os.PathLike[str], delimiter: str = '\t', skip_bad: bool = True, preauthorized_uids: Iterable[str] | None = None) -> None:
        r"""
        Expect files of the following format:

        Unique_ID, start, stop, domain_type, key1:value1, key2:value2, ..., keyn:valuen

        Note that the first four arguments are required, while all of the 
        key:value pairs are optional. Key value must be separated by a ':', 
        but any delimiter (other than ':') 
        
        is allowed.

        When created, this constructor parses the keyfile to generate a .data 
        class object, 
        which itself maps a uniqueID to a list of domain dictionaries.

        Domain dictionaries have the following key-value pairs

        REQUIRED::
            start                : int (domain start position)
            end                  : int (domain end position)
            domain_type          : string (domain type)

            OPTIONAL:
            attributes           : dictionary of arbitrary key-value pairs 
                                   that will be associated with the domain

        Parameters
        ----------------
        
        filename : str
            Name of the shephard domains file to read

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

        preauthorized_uids : list of str (default = None)
            List of unique_IDs that are allowed to be added to the domains
            dictionary. If None then all domains are allowed. Avoids parsing
            lines that are not needed into the interface objects


        """

        bad_count = 0

        # number of lines skipped because their unique_ID was not preauthorized
        # (used to warn when a file matches nothing in the Proteome)
        self.n_unmatched: int = 0

        # number of lines whose unique_ID WAS preauthorized, whether or not
        # the rest of the line could then be parsed
        self.n_matched: int = 0

        interface_tools.validate_delimiter(delimiter, 'reading a domains file')

        content = interface_tools.read_lines(filename, 'reading a domains file')

        # convert the preauthorized uids to a set for faster lookup.
        if preauthorized_uids is not None:
            preauthorized_uids = set(preauthorized_uids)

        ID2domain: DomainsDictionary = {}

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

            try:
                unique_ID = sline[0].strip()

                if len(unique_ID) == 0:
                    raise InterfaceException('unique_ID (column 1) is empty')

                # check if UID associated with this line is found in the
                # preauthorized list. If not, skip this line
                if preauthorized_uids is not None and unique_ID not in preauthorized_uids:
                    self.n_unmatched = self.n_unmatched + 1
                    continue

                self.n_matched = self.n_matched + 1

                start = general_utilities.cast_position(sline[1], InterfaceException, name='start (column 2)')
                end = general_utilities.cast_position(sline[2], InterfaceException, name='end (column 3)')
                domain_type = sline[3].strip()

                if len(domain_type) == 0:
                    raise InterfaceException('domain_type (column 4) is empty')

                # if some key/value pairs were included then parse these out one at a
                # time. Note this sits INSIDE the try/except so a malformed attribute
                # is covered by skip_bad in the same way as any other parsing error
                attributes = {}
                if len(sline) > 4:
                    attributes = interface_tools.parse_key_value_pairs(sline[4:], filename, linecount, line)

            except Exception as e:

                msg = f'Failed parsing file [{filename}] on line [{linecount}].\n\nException raised: {str(e)}\n\nline printed below:\n{line}'

                # if we're skipping bad things then...
                if skip_bad and bad_count < MAX_BAD_COUNT:
                    bad_count = bad_count + 1
                    shephard_exceptions.print_warning(msg + f"\nSkipping this line (count {bad_count} of {MAX_BAD_COUNT} ...)")
                    continue
                else:
                    raise InterfaceException(msg)

            if unique_ID in ID2domain:
                ID2domain[unique_ID].append({'start':start, 'end':end, 'domain_type':domain_type, 'attributes':attributes})
            else:
                ID2domain[unique_ID] =[{'start':start, 'end':end, 'domain_type':domain_type, 'attributes':attributes}]

        self.data: DomainsDictionary = ID2domain



##############################################
##                                          ##
##     PUBLIC FACING FUNCTIONS BELOW        ##
##                                          ##
##############################################


## ------------------------------------------------------------------------
##
def add_domains_from_file(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', autoname: bool = False, return_dictionary: bool = False, safe: bool = True, skip_bad: bool = True, verbose: bool = True) -> DomainsDictionary | None:
    r"""
    Function that takes a correctly formatted shephard 'domains' file and 
    reads all domains into the passed Proteome.
    
    Expect Domain files to have the following format:

    One domain per line where with the format::
    
            1       2    3       4            5            6                   n
        Unique_ID start stop domain_type key_1:value_1 key_2:value_2 ... key_n:value_n

    A couple of key points here:

        * The default delimiter is tabs ('\\t') but this can be changed with 
          the delimiter argument. 
          
        * The first four elements in the each line are required, while all of 
          the key:value pairs are optional

        * Attribute key-value pairs must be separated by a ``:`` character. 
          As a result any column delimiter (other than ``:``) can be used, 
          but ``:`` is reserved for this role
          
    Parameters
    ----------
    proteome : shephard.proteome.Proteome
        Proteome object to which domains will be added

    filename : str
        Name of the shephard domains file to read

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file.

    autoname : bool (default = False)
        If autoname is set to True, this function ensures each domain ALWAYS 
        has a unique name - i.e. the allows for multiple domains to be 
        perfectly overlapping in position and type. This is generally not 
        going to be required and/or make sense, but having this feature in 
        place is useful. In general we want to avoid this as it makes it 
        easy to include duplicates which by default are prevented when 
        autoname = False. 

    return_dictionary : bool, default=False
        If set to true, this function will return the domains dictionary
        and will NOT add that dictionary to the proteome - i.e. the
        function basically becomes a parser for SHEPHARD-compliant
        domains files. Note that only lines whose unique_ID matches a
        protein in the passed Proteome are included in the dictionary.

    safe : bool (default = True)
        If set to True then any exceptions raised during the domain-adding
        process (i.e. after file parsing) are acted on. If set to false,
        exceptions simply mean the domain in question is skipped. Note if
        set to False, pre-existing domains with the same name would be
        silently overwritten (although this is not consider an error),
        while overwriting will trigger an exception in safe=True. There
        are various reasons domain addition could fail (start/end position
        outside of the protein limits etc) and so if verbose=True then the
        cause of an exception is also printed to screen. It is highly
        recommend that if you choose to use safe=False you also set
        verbose=True.

    skip_bad : bool (default = True)
        Flag that means if bad lines (lines that trigger an exception) are
        encountered the code will just skip them. By default this is true,
        which adds a certain robustness to file parsing, but could also
        hide errors. Note that if lines are skipped a warning will be
        printed (regardless of verbose flag). Note also that no more than
        MAX_BAD_COUNT (10) bad lines will be skipped - if more than this
        many bad lines are found an InterfaceException is raised even
        when skip_bad is True.

    verbose : bool (default  = True)
        Flag that defines how 'loud' output is. Will warn about errors on
        adding domains, and if none of the lines in the file match a
        protein in the Proteome.

    Returns
    -----------
    None or dict
        If return_dictionary is set to False (default) then this function
        has no return value, but the domains are added to the Proteome object
        passed as the first argument. If return_dictionary is set to True
        the function returns the parsed domains dictionary without
        adding the newly-read domains to the proteome.

    Raises
    -----------
    InterfaceException
        If the file cannot be read (e.g. it does not exist, is compressed,
        or is not UTF-8 text), if the delimiter is invalid, or if more than
        MAX_BAD_COUNT lines are malformed.

    """

    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_domains_from_file (si_domains)')

    # next read in the file
    domains_interface = _DomainsInterface(filename,
                                          delimiter = delimiter,
                                          skip_bad=skip_bad,
                                          preauthorized_uids = proteome.proteins)

    interface_tools.warn_if_nothing_matched(domains_interface.n_unmatched, domains_interface.n_matched, filename, verbose)

    if return_dictionary:
        return domains_interface.data

    # finally add the domains from the dictionary generated by the
    # DomainsInterface parser
    add_domains_from_dictionary(proteome, domains_interface.data, autoname=autoname, safe=safe, verbose=verbose)

    # explicit, because the function returns a dictionary when return_dictionary
    # is True
    return None



## ------------------------------------------------------------------------
##
def add_domains_from_dictionary(proteome: Proteome, domain_dictionary: DomainsDictionary, autoname: bool = False, safe: bool = True, verbose: bool = True) -> None:
    """
    Function that takes a correctly formatted Domains dictionary and will add 
    those domains to the proteins in the Proteome.
    
    Domains dictionaries are key-value pairs, where the key is a unique_ID 
    associated with a given protein, and the value is a list of dictionaries. 
    Each subdictionary has four key-value pairs::

       * 'start' = start position (int showing start of the domain, starting at 1)

       * 'end' = end position (int showing end of the domain, inclusive)

       * 'domain_type' = domain type (string that names the domain)

       * 'attributes' = dictionary of arbitrary key:value pairings (optional)

    The start and end positions should be locations within the sequence 
    defined  by the unique_ID, and if they are out of the sequence bounds 
    this will throw an exception. Domain type is a string that names the type 
    of domain. The attributes dictionary is an arbitrary key-value pair 
    dictionary where key-values map an arbitrary key to an arbitrary value 
    (read in as strings).
    
    In this way, each domain that maps to a give unique_ID will be added. 
    Note the attribute is optional.
    
    Parameters
    ----------
    proteome : Proteome object
        Proteome object to which domains will be added

    domain_dictionary : dict
        Dictionary that maps unique_IDs to a list of one or more domain 
        dictionaries

    autoname : bool (default = False)
        If autoname is set to true, this function ensures each domain 
        ALWAYS has a unique name - i.e. the allows for multiple domains 
        to be perfecly overlapping in position and type. This is generally 
        not going to be required and/or make sense, but having this feature 
        in place is useful. In general we want to avoid this as it makes it 
        easy to include duplicates which by default are prevented when 
        autoname = False. 
    
    safe : bool (default = True)
        If set to True then any exceptions raised during the Domain-adding 
        process are acted on. If set to False, exceptions simply mean the 
        domain in question is skipped. Note if set to False, pre-existing 
        Domains with the same name would be silently overwritten (although 
        this is not consider an error), while overwriting will trigger an 
        exception in safe=True There are various reasons Domain addition 
        could fail (start/end position outside of the protein limits etc.) 
        and so if verbose=True then the cause of an exception is also printed 
        to screen. It is highly recommend that if you choose to use safe=False 
        you also set verbose=True. 
    
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding domains.

    Returns
    -----------
    None
        No return value, but domains are added to the Proteome object passed 
        as the first argument.
    
    """
    # Note - the safe keyword is actually dealt with in this function in conjunction with the Verbose
    # keyword, so we pass safe=False to the add_domain function and then catch the exception in this
    # function.

    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_domains_from_dictionary (si_domains)')

    # check the dictionary is correctly structured before we add anything,
    # so malformed input fails cleanly rather than part-way through
    interface_tools.check_annotation_dictionary(domain_dictionary, ['start', 'end', 'domain_type'], 'add_domains_from_dictionary (si_domains)')

    # iterate the (typically smaller) dictionary rather than every protein
    # in the proteome; protein() is an O(1) dict lookup
    # the names of the Domains each protein had before this call, so the
    # Domains it adds can be removed again if a later Domain cannot be added
    # (see below)
    domain_names_before: dict[str, set[str]] = {}

    for unique_ID in domain_dictionary:

        protein = proteome.protein(unique_ID, safe=False)
        if protein is None:
            continue

        for domain in domain_dictionary[unique_ID]:

            start       = domain['start']
            end         = domain['end']
            domain_type = domain['domain_type']
            ad          = domain.get('attributes', {})

            # try and add the domain...
            try:
                if protein.unique_ID not in domain_names_before:
                    domain_names_before[protein.unique_ID] = set(protein.domain_names)

                protein.add_domain(start, end, domain_type, attributes=ad, safe=safe, autoname=autoname)
            except (ProteinException, DomainException) as e:

                msg=f'- skipping domain at {start}-{end} on {protein}'
                if safe:

                    # remove the Domains this call has already added, so a Domain
                    # that cannot be added part-way through does not leave the 
                    # Proteome half-annotated (re-running after fixing the problem
                    # would otherwise fail, because the earlier Domains already 
                    # exist). With safe=True no existing Domain can have been 
                    # over-written, so every Domain a protein did not have before
                    # was added by this call
                    for annotated_unique_ID in domain_names_before:
                        annotated_protein = proteome.protein(annotated_unique_ID)
                        for domain_name in annotated_protein.domain_names:
                            if domain_name not in domain_names_before[annotated_unique_ID]:
                                annotated_protein.remove_domain(annotated_protein.domain(domain_name))

                    msg=f'- unable to add domain at {start}-{end} on {protein} (no domains were added)'
                    shephard_exceptions.print_and_raise_error(msg, e)
                else:
                    if verbose:
                        shephard_exceptions.print_warning(f'{msg}: {e}')
                    continue
                

## ------------------------------------------------------------------------
##               
def add_domain_attributes_from_file(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', safe: bool = True, add_new: bool = True, skip_bad: bool = True, verbose: bool = True) -> None:
    r"""
    Function that takes a correctly formatted 'domain' files and reads 
    all domain attributes adding them to domains in the passed proteome, 
    if new domains are inclued the add_new flag determins if new domains 
    are added.
    
    The function expects a standard SHEPHARD domains file, i.e. one domain
    defined per line (although the same protein can appear multiple
    times)::

       Unique_ID  start  end  domain_type  key1:value1  key2:value2 ... keyn:valuen

    A domain in the file is matched to an existing domain in the Proteome
    by its unique_ID, start, end, and domain_type. The attributes of a
    matched domain are added to the existing domain; unmatched domains are
    added as new domains if add_new is True.

    A couple of key points here:

    * The default delimiter is tabs ('\\t') but this can be changed with the delimiter argument

    * Key value must be separated by a ':', as a result, any delimiter (other than ':') can be used, but ':' is reserved for this role.

    * Lines whose unique_ID does not match a protein in the Proteome are ignored.

    Parameters
    ------------
    proteome : Proteome Object
        Proteome object to which attributes will be added

    filename : str
        Name of the shephard domains file to read

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file.

    add_new : boolean (default = True)
        If set to True then any new found domains are added to their
        associated protein. If False any unfound domains are not added
        and are skipped over.

    safe : bool (default = True)
        If set to True then any exceptions raised while adding an
        attribute (or a new domain) are raised. If set to False, the
        attribute or domain in question is skipped instead. Note if set
        to False, pre-existing domain attributes with the same name will
        be silently overwritten, while with safe=True trying to overwrite
        an existing attribute raises an exception.

    skip_bad : bool (default = True)
        Flag that means if bad lines (lines that trigger an exception) are 
        encountered the code will just skip them. By default this is true, 
        which adds a certain robustness to file parsing, but could also hide
        errors. Note that if lines are skipped a warning will be printed 
        (regardless of verbose flag). Note also that no more than
        MAX_BAD_COUNT (10) bad lines will be skipped - if more than this
        many bad lines are found an InterfaceException is raised even
        when skip_bad is True.
    
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on
        adding attributes, and if none of the lines in the file match a
        protein in the Proteome.

    Returns
    -----------
    None
        No return value, but domain attributes (and possibly new domains)
        are added to the Proteome object passed as the first argument.

    """
    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_domain_attributes_from_file (si_domains)')

    # next read in the domain file. Lines for proteins that are not in the
    # Proteome are ignored downstream anyway, so we skip them at parse time
    domains_interface = _DomainsInterface(filename,
                                          delimiter,
                                          skip_bad=skip_bad,
                                          preauthorized_uids=proteome.proteins)

    interface_tools.warn_if_nothing_matched(domains_interface.n_unmatched, domains_interface.n_matched, filename, verbose)

    # finally add the domains from the dictionary generated by the DomainsInterface parser
    add_domain_attributes_from_dictionary(proteome, 
                                           domains_interface.data, 
                                           add_new=add_new,
                                           safe=safe, 
                                           verbose=verbose)

## ------------------------------------------------------------------------
##
def add_domain_attributes_from_dictionary(proteome: Proteome, domain_dictionary: DomainsDictionary, add_new: bool = True, safe: bool = True, verbose: bool = True) -> None:
    """
    Function that takes a correctly formatted Domains dictionary and will 
    add those associated attributes domains to the proteins in the Proteome.
    
    Domains dictionaries are key-value pairs, where the key is a unique_ID
    associated  with a given protein, and the value is a list of
    dictionaries (i.e. the same format used by add_domains_from_dictionary()).
    Each subdictionary has the following key-value pairs:

       * 'start' = start position (int showing start of the domain, starting at 1)

       * 'end' = end position (int showing end of the domain, inclusive)

       * 'domain_type' = domain type (string that names the domain)

       * 'attributes'  = dictionary of arbitrary key:value pairings (optional)

    Each domain is matched to an existing domain in the protein by its
    start, end, and domain_type. If a match is found the attributes are
    added to the existing domain; if not, the domain is added as a new
    domain when add_new is True. The start and end positions should be
    locations within the sequence defined by the unique_ID, and if they
    are out of the sequence bounds this will throw an exception. Entries
    whose unique_ID does not match a protein in the Proteome are ignored.

    Parameters
    ----------
    proteome : Proteome object
        Proteome object to which domains will be added

    domain_dictionary : dict
        Dictionary that maps unique_IDs to a list of one or more domain 
        dictionaries.

    add_new : boolean (default = True)
        If set to True then any new found domains are added to their
        associated protein. If False any unfound domains are not added
        and are skipped over.

    safe : bool (default = True)
        If set to True then any exceptions raised during the Domain-adding 
        process are acted on. If set to False, exceptions simply mean the 
        domain in question is skipped. Note if set to False, pre-existing 
        Domains with the same name would be silently overwritten (although 
        this is not consider an error), while overwriting will trigger an 
        exception in safe=True There are various reasons Domain addition 
        could fail (start/end position outside of the protein limits etc.) 
        and so if verbose=True then the cause of an exception is also printed 
        to screen. It is highly recommend that if you choose to use safe=False 
        you also set verbose=True. 
    
    verbose : bool (default = True)
        Flag that defines how 'loud' output is. Will warn about errors 
        on adding domains.

    Returns
    -----------
    None
        No return value, but domains are added to the Proteome object passed 
        as the first argument.
    
    """
    # Note - the safe keyword is actually dealt with in this function in conjunction with the Verbose
    # keyword, so we pass safe=False to the add_domain function and then catch the exception in this
    # function.


    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_domain_attributes_from_dictionary (si_domains)')

    # check the dictionary is correctly structured before we add anything
    interface_tools.check_annotation_dictionary(domain_dictionary, ['start', 'end', 'domain_type'], 'add_domain_attributes_from_dictionary (si_domains)')

    # iterate proteins with new domains
    for unique_ID in domain_dictionary:

        # check if protein in proteome
        if unique_ID in proteome:

            # build dict of local domains with domain IDs as keys
            local_domain_dict = {f"{d.domain_type}_{int(d.start)}_{int(d.end)}": d for d in proteome.protein(unique_ID).domains}

            # iterate new domains
            for new_domain in domain_dictionary[unique_ID]:

                # note we use cast_position (rather than int) so a non-integer 
                # start or end raises, rather than being truncated and the 
                # attributes being added to the wrong Domain
                new_start = general_utilities.cast_position(new_domain['start'], InterfaceException, name=f'add_domain_attributes_from_dictionary (si_domains): Domain start for unique_ID [{unique_ID}]')
                new_end = general_utilities.cast_position(new_domain['end'], InterfaceException, name=f'add_domain_attributes_from_dictionary (si_domains): Domain end for unique_ID [{unique_ID}]')
                new_domain_ID = f"{new_domain['domain_type']}_{new_start}_{new_end}"

                # check if domain is in local domain by ID
                if new_domain_ID in local_domain_dict:
                    local_domain = local_domain_dict[new_domain_ID]
                    ad = new_domain.get('attributes') or {}

                    # merge attributes
                    for k, v in ad.items():

                        try:
                            local_domain.add_attribute(k, v, safe=safe)
                        except (ProteinException, DomainException) as e:

                            msg = f"- skipping attribute being added to {unique_ID} for domain type {new_domain['domain_type']}, with start={new_domain['start']} and end={new_domain['end']})"
                            if safe:
                                shephard_exceptions.print_and_raise_error(msg, e)
                            else:
                                if verbose:
                                    shephard_exceptions.print_warning(f'{msg}: {e}')
                                continue

                    # move on to next new domain
                    continue

                # add new domain if new domain not found and flag is true
                if add_new:
                    ad = new_domain.get('attributes', {})

                    # try and add the domain...
                    try:
                        proteome.protein(unique_ID).add_domain(new_domain['start'], new_domain['end'], new_domain['domain_type'], attributes=ad, safe=safe)

                        # record the new Domain, so a later entry for the same 
                        # Domain adds its attributes to it. Without this the later
                        # entry is treated as new again, which raises with 
                        # safe=True and replaces the Domain (losing the attributes
                        # from this entry) with safe=False
                        added_domain = proteome.protein(unique_ID).domain(new_domain_ID, safe=False)
                        if added_domain is not None:
                            local_domain_dict[new_domain_ID] = added_domain
                    except (ProteinException, DomainException) as e:

                        msg=f"- skipping domain at {new_domain['start']}-{new_domain['end']} on {proteome.protein(unique_ID)}"
                        if safe:
                            shephard_exceptions.print_and_raise_error(msg, e)
                        else:
                            if verbose:
                                shephard_exceptions.print_warning(f'{msg}: {e}')
                            continue


    
## ------------------------------------------------------------------------
##
def write_domains(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', domain_types: list[str] | None = None) -> None:
    r"""
    Function that writes out domains to a SHEPHARD domains file. Note that
    attributes are converted to a string, which for simple attributes is 
    reasonable but is not really a viable stratergy for complex objects, 
    although this will not yeild and error.
            
    Parameters
    -----------

    proteome :  Proteome object
        Proteome object from which the domains will be extracted from

    filename : str
        Filename that will be used to write the new domains file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\t' Which is recommended to maintain compliance 
        with default `add_domains_from_file()` function.

    domain_types : list (default None)
        Lets you define a list of one or more domain types that will
        be written out. Domain types are passed as strings which should
        map to named domain types in the Proteome.
        
    Returns
    --------
    None
        No return type, but generates a new file with the complete 
        set of domains from this proteome written to disk.
        

    """

    interface_tools.check_proteome(proteome, 'write_domains (si_domains)')
    interface_tools.validate_delimiter(delimiter, 'write_domains (si_domains)')
    interface_tools.check_output_file(filename, 'write_domains (si_domains)')

    # added so that we ensure domain_types is a list if passed
    if domain_types is not None:
        if type(domain_types) is not list:
            raise InterfaceException('When passing a domain_type this must be a list')
        

    with open(filename, 'w', encoding='utf-8') as fh:
        for protein in proteome:
            for d in protein.domains:

                # if domain_types is passed check if each domain
                # is found in the list
                if domain_types is not None:
                    if d.domain_type not in domain_types:
                        continue

                line = __build_domain_line(d, delimiter)
                
                fh.write(line)

## ------------------------------------------------------------------------
##
def write_domains_from_list(domain_list: Iterable[Domain], filename: str | os.PathLike[str], delimiter: str = '\t') -> None:
    r"""
    Function that writes out domains to a SHEPHARD domains file from a list
    of Domain objects. 
    Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.
            
    Parameters
    -----------

    domain_list : List of Domain objects
        List of domain objects which will be written

    filename : str
        Filename that will be used to write the new domains file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default is 
        '\\t' which is recommended to maintain compliance with default 
        `add_domains_from_file()` function
       
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        domains from this proteome written to disk.

    """

    interface_tools.validate_delimiter(delimiter, 'write_domains_from_list (si_domains)')
    interface_tools.check_output_file(filename, 'write_domains_from_list (si_domains)')

    # note this also converts a generator to a list, since we pass over the
    # Domains twice
    domain_list = interface_tools.as_list(domain_list, 'write_domains_from_list (si_domains)', 'Domain objects')

    # first check if items in the list are Domain objects
    for d in domain_list:
        interface_tools.check_domain(d, 'write_domains_from_list')


    with open(filename, 'w', encoding='utf-8') as fh:
        for d in domain_list:

            line = __build_domain_line(d, delimiter)

            fh.write(line)


## ------------------------------------------------------------------------
##
def __build_domain_line(d: Domain, delimiter: str) -> str:
    """
    Internal function that takes a Domain object and returns a line that can
    be written to a Domains file. This is called internally by functions that
    write Domains.

    Parameters
    ----------------------
    d : shephard.Domain
        Domain object being converted to a string

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is the tab character ('\\t'), which is recommended to 
        maintain compliance with default SHEPHARD file-reading functions.     

    Returns
    --------------
    str
        Returns a string that is ready to be written to file

    """

    # systematically construct each line in the file. Note the free-text
    # fields (unique_ID and domain_type) are cleaned of the delimiter, since
    # e.g. a domain type of 'Zinc finger, C2H2' written with a comma delimiter
    # would otherwise produce a file that cannot be read back in
    line = ''
    line = line + interface_tools.clean_string(d.protein.unique_ID, delimiter) + delimiter

    start = d.start
    line = line + str(start) + delimiter

    end = d.end
    line = line + str(end) + delimiter

    domain_type = interface_tools.clean_string(d.domain_type, delimiter)
            
    # note last required element has no trailing delimiter
    line = line + domain_type

    if d.attributes:
        for k in d.attributes:

            # note the value is only cleaned of the delimiter (and newlines) - it
            # may contain colons, since the reader splits each key:value pair on 
            # the FIRST colon. The key, however, cannot contain a colon (or the
            # delimiter), so it is cleaned of both
            atrbt = interface_tools.clean_string(d.attribute(k), delimiter)
            key   = interface_tools.full_clean_string(k, delimiter)
            line = line + delimiter + f"{key}:{atrbt}" 

    line = line + "\n"

    return line
