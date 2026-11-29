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
import shephard.exceptions as shephard_exceptions
from shephard.exceptions import InterfaceException, ProteinException, SiteException

if TYPE_CHECKING:
    from shephard.proteome import Proteome
    from shephard.site import Site

MAX_BAD_COUNT  = 10

# a sites dictionary, as read from a SHEPHARD Sites file and as taken by
# add_sites_from_dictionary(): maps a unique_ID to a list of site
# dictionaries, each with the keys 'position' (int), 'site_type' (str),
# 'symbol' (str or None), 'value' (float or None) and, optionally,
# 'attributes' (a dictionary of attribute name:value pairs)
SitesDictionary: TypeAlias = dict[str, list[dict[str, Any]]]

class _SitesInterface:

    def __init__(self, filename: str | os.PathLike[str], delimiter: str = '\t', skip_bad: bool = True, preauthorized_uids: Iterable[str] | None = None) -> None:
        """
        Expect files of the following format:
        
        A SHEPHARD sites file is a tab (or other) delineated file where each 
        line has the following convention::
    
               1        2          3       4      5   [      6            7        ...     n         ] 
            Unique_ID position site_type symbol value [key_1:value_1 key_2:value_2 ... key_n:value_n ]
    
        Each line has five required values and then can have as many key:value pairs as may be
        desired.

        Note that the first four arguments are required, while all of the 
        key:value pairs are optional. Key value must be separated by a ':', 
        but any delimiter (other than ':') is allowed. 

        Parameters
        ----------------
        
        filename : str
            Name of the shephard domains file to read

        delimiter : str (default = \t)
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
            List of unique_IDs that are allowed to be added to the sites
            dictionary. If None then all sites are allowed. Avoids parsing
            lines that are not needed into the interface objects

        """

        bad_count = 0

        # number of lines skipped because their unique_ID was not preauthorized
        # (used to warn when a file matches nothing in the Proteome)
        self.n_unmatched: int = 0

        # number of lines whose unique_ID WAS preauthorized, whether or not
        # the rest of the line could then be parsed
        self.n_matched: int = 0

        interface_tools.validate_delimiter(delimiter, 'reading a sites file')

        content = interface_tools.read_lines(filename, 'reading a sites file')

        # convert the preauthorized uids to a set for faster lookup
        if preauthorized_uids is not None:
            preauthorized_uids = set(preauthorized_uids)

        ID2site: SitesDictionary = {}
        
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
                
                position = general_utilities.cast_position(sline[1], InterfaceException, name='position (column 2)')
                site_type = sline[2].strip()

                if len(site_type) == 0:
                    raise InterfaceException('site_type (column 3) is empty')

                # this enables the symbol to be None if there is no symbolic
                # information associated with a site. Note the writer emits
                # 'None' for an unset symbol, so without this a Site written
                # out and read back in gained the literal string 'None' as its
                # symbol (the value field, below, has always been handled this
                # way - the two are now consistent)
                tmp = sline[3].strip()
                if tmp == 'None':
                    symbol = None
                else:
                    symbol = tmp

                # this enables the value to be None if you
                # write a symbol where there's no value associated
                # with a site
                tmp = sline[4].strip()
                if tmp == 'None':
                    value = None
                else:
                    value = interface_tools.parse_float(tmp)

                # if there's more, parse the attribute dictionary entries. Note this
                # sits INSIDE the try/except so a malformed attribute is covered by
                # skip_bad in the same way as any other parsing error
                attributes = {}
                if len(sline) > 5:
                    attributes = interface_tools.parse_key_value_pairs(sline[5:], filename, linecount, line)

            except Exception as e:
                msg = f'Failed parsing file [{filename}] on line [{linecount}].\n\nException raised: {str(e)}\n\nline printed below:\n{line}'

                # should update this to also display the actual error...
                if skip_bad and bad_count < MAX_BAD_COUNT:
                    bad_count = bad_count + 1
                    shephard_exceptions.print_warning(msg + f"\nSkipping this line (count {bad_count} of {MAX_BAD_COUNT} ...)")
                    continue
                else:
                    raise InterfaceException(msg)

            if unique_ID in ID2site:
                ID2site[unique_ID].append({'position':position, 'site_type':site_type, 'symbol':symbol, 'value':value, 'attributes':attributes})
            else:
                ID2site[unique_ID] =[{'position':position, 'site_type':site_type, 'symbol':symbol, 'value':value, 'attributes':attributes}]

        self.data: SitesDictionary = ID2site



##############################################
##                                          ##
##     PUBLIC FACING FUNCTIONS BELOW        ##
##                                          ##
##############################################


## ------------------------------------------------------------------------
##
def add_sites_from_file(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', return_dictionary: bool = False, safe: bool = True, skip_bad: bool = True, verbose: bool = True) -> SitesDictionary | None:
    r"""
    Function that provides the user-facing interface for reading correctly 
    configured SHEPHARD sites files and adding those sites to the proteins 
    of interest.
    
    
    A SHEPHARD sites file is a tab (or other) delineated file where each 
    line has the following convention::
    
          1        2          3       4      5   [      6            7        ...     n         ] 
       Unique_ID position site_type symbol value [key_1:value_1 key_2:value_2 ... key_n:value_n ]
    
    Each line has five required values and then can have as many key:value pairs as may be
    desired.


    Parameters
    ----------
    proteome : Proteome
        Proteome object to which we're adding sites. Note that ONLY sites 
        for which a protein is found will be used. Protein-Site 
        cross-referencing is done using the protein's unique_ID which 
        should be the key used in the sites_dictionary

    filename : str
        Name of the shephard site file to be read

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file. 

    return_dictionary : bool, default=False
        If set to true, this function will return the sites dictionary 
        and will NOT add that dictionary to the proteome - i.e. the 
        function basically becomes a parser for SHEPHARD-compliant        
        sites files. Note that only lines whose unique_ID matches a
        protein in the passed Proteome are included in the dictionary.

    safe : bool (default = True)
        If set to True then any exceptions raised during the site-adding 
        process (i.e. after file parsing) are acted on. If set to False, 
        exceptions simply mean the site in question is skipped. There are 
        various reasons site addition could fail (e.g. site falls outside 
        of protein position so if verbose=True then the cause of an exception 
        is also printed to screen. It is highly recommend that if you choose 
        to use safe=False you also set verbose=True. Default = True.
        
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
        Flag that defines how 'loud' output is. Will warn about errors 
        on adding sites, and if none of the lines in the file match a
        protein in the Proteome.
        
    Returns
    ---------
    None or dict
        If return_dictionary is set to False (default) then this function 
        has no return value, but the sites are added to the Proteome object 
        passed as the first argument. If return_dictionary is set to True 
        the function returns the parsed sites dictionary without adding the 
        newly-read sites to the proteome.

    """

    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_sites_from_file (si_sites)')

    # build the SitesInterface object
    sites_interface = _SitesInterface(filename,
                                      delimiter=delimiter,
                                      skip_bad=skip_bad,
                                      preauthorized_uids = proteome.proteins)

    interface_tools.warn_if_nothing_matched(sites_interface.n_unmatched, sites_interface.n_matched, filename, verbose)

    if return_dictionary:
        return sites_interface.data


    # finally add the site from the dictionary generated by the
    # SitesInterface parser
    add_sites_from_dictionary(proteome, sites_interface.data, safe, verbose)

    # explicit, because the function returns a dictionary when return_dictionary
    # is True
    return None



## ------------------------------------------------------------------------
##
def add_sites_from_dictionary(proteome: Proteome, sites_dictionary: SitesDictionary, safe: bool = True, verbose: bool = False) -> None:
    """
    Function that takes a correctly formatted Sites dictionary and will add 
    those Sites to the proteins in the Proteome.
    
    Sites dictionaries are key-value pairs, where the key is a unique_ID 
    associated with a given Protein, and the value is a list of dictionaries. 
    Each subdirectionay has the following elements::
    
        'position'   = site position
        'site_type'  = site type
        'symbol'     = site symbol 
        'value'      = site value 
        'attributes' = site attribute dictionary

    In this way, each site that maps to a give unique_ID will be added to 
    the associated protein. The use of a list of dictionaries (as opposed
    to a simple unique_ID:site_dictionary pairing) means multiple sites 
    for a single protein can be added at once.

    Parameters
    -------------

    proteome : Proteome
        Proteome object to which we're adding sites. Note that ONLY sites 
        for which a protein is found will be used. Protein:Site 
        cross-referencing is done using the protein's unique_ID        
        which should be the key used in the sites_dictionary

    sites_dictionary : dict
        A sites dictionary (defined above) is dictionary that maps a 
        unique_ID back to a list of dictionaries, where each 
        subdictionay has five elements, desribed above.

        Recall the only type-specific values (position and value) are 
        cast automatically when a site is added by the Protein object, 
        so there is no need to do that in this function too.

        Extra key-value paris in each sub-dictionary are ignored

    safe : bool (default = True)
        If set to True then any exceptions raised during the site-adding 
        process are acted on. If set to false, exceptions simply mean the 
        site in question is skipped. There are various reasons site addition 
        could fail (notably position of the site is outside of the protein 
        limits) and so if verbose=True then the cause of an exception is
        also printed to screen. It is highly recommend that if you choose to
        use safe=False you also set verbose=True

    verbose : bool (default = False)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding sites.

    Returns
    ---------
    None
        No return value, but adds all of the passed sites to the protein
    
    """
    
    interface_tools.check_proteome(proteome, 'add_sites_from_dictionary (si_sites)')

    # check the dictionary is correctly structured before we add anything,
    # so malformed input fails cleanly rather than part-way through
    interface_tools.check_annotation_dictionary(sites_dictionary, ['position', 'site_type', 'symbol', 'value'], 'add_sites_from_dictionary (si_sites)')

    # iterate the (typically smaller) dictionary rather than every protein
    # in the proteome; protein() is an O(1) dict lookup
    # the Sites added by this call, so they can be removed again if a later
    # Site cannot be added (see below)
    added_sites: list[Site] = []

    for unique_ID in sites_dictionary:

        protein = proteome.protein(unique_ID, safe=False)
        if protein is None:
            continue

        for site in sites_dictionary[unique_ID]:

            position = site['position']
            site_type = site['site_type']
            symbol = site['symbol']
            value = site['value']
            ad = site.get('attributes', {})

            # assuming we can read all five params try and add the site
            try:
                protein.add_site(position, site_type, symbol, value, attributes = ad)

                # the new Site is the last one at its position
                added_sites.append(protein.site(position)[-1])


            except (ProteinException, SiteException) as e:
                msg=f'- skipping site {site_type} at {position} on {protein}'
                if safe:

                    # remove the Sites this call has already added, so a Site that
                    # cannot be added part-way through does not leave the Proteome
                    # half-annotated. This matters because Sites are not unique: 
                    # re-running after fixing the problem would otherwise add the 
                    # earlier Sites a second time
                    for added_site in added_sites:
                        added_site.protein.remove_site(added_site)

                    msg=f'- unable to add site {site_type} at {position} on {protein} (no sites were added)'
                    shephard_exceptions.print_and_raise_error(msg, e)
                else:
                    if verbose:
                        shephard_exceptions.print_warning(f'{msg}: {e}')
                    continue
  

                  
## ------------------------------------------------------------------------
##
def write_sites(proteome: Proteome, filename: str | os.PathLike[str], delimiter: str = '\t', site_types: list[str] | None = None) -> None:
    r"""
    Function that writes out sites to file in a standardized format. Note 
    that attributes are converted to a string, which for simple attributes 
    is reasonable but is not really a viable stratergy for complex objects, 
    although this will not yeild and error.

    If a site_types list is provided, only site_types that match to
    strings in this list are written out.
    
    Parameters
    -----------
    proteome :  Proteome
        Proteome object from which the sites will be extracted from

    filename : str
        Filename that will be used to write the new sites file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is the tab character ('\\t'), which is recommended to 
        maintain compliance with default SHEPHARD file-reading functions.     

    site_types : list (default = None)
        If provided, a list of one or more site types (strings); only
        Sites whose site_type is in this list are written out.

    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        sites from this proteome written to disk.
        

    """

    interface_tools.check_proteome(proteome, 'write_sites (si_sites)')
    interface_tools.validate_delimiter(delimiter, 'write_sites (si_sites)')
    interface_tools.check_output_file(filename, 'write_sites (si_sites)')

    # added so that we ensure site_types is a list if passed
    if site_types is not None:
        if type(site_types) is not list:
            raise InterfaceException('When passing a site_type this must be a list')


    with open(filename, 'w', encoding='utf-8') as fh:
        for protein in proteome:
            for s in protein.sites:

                # if we're using site_types and the current sites 
                if site_types is not None:
                    if s.site_type not in site_types:
                        continue

                # build a line 
                # if the passed parameter site_types is being
                # used
                line = __build_site_line(s, delimiter)

                fh.write(f"{line}")



## ------------------------------------------------------------------------
##
def write_sites_from_list(site_list: Iterable[Site], filename: str | os.PathLike[str], delimiter: str = '\t') -> None:
    r"""
    Function that writes out sites to a SHEPHARD sites file from a list
    of Site objects. 
    Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.
            
    Parameters
    -----------

    site_list : List of Site objects
        List of site objects which will be written

    filename : str
        Filename that will be used to write the new sites file

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default is 
        '\\t' which is recommended to maintain compliance with default 
        `add_sites_from_file()` function
       
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        sites from this proteome written to disk.

    """

    interface_tools.validate_delimiter(delimiter, 'write_sites_from_list (si_sites)')
    interface_tools.check_output_file(filename, 'write_sites_from_list (si_sites)')

    # note this also converts a generator to a list, since we pass over the
    # Sites twice
    site_list = interface_tools.as_list(site_list, 'write_sites_from_list (si_sites)', 'Site objects')

    # first check if items in the list are site objects
    for s in site_list:
        interface_tools.check_site(s, 'write_sites_from_list')

    with open(filename, 'w', encoding='utf-8') as fh:

        # for each site in the list
        for s in site_list:

            # build a line 
            # if the passed parameter site_types is being
            # used
            line = __build_site_line(s, delimiter)

            fh.write(f"{line}")



## ------------------------------------------------------------------------
##
def __build_site_line(s: Site, delimiter: str) -> str:
    """
    Internal function that takes a Site object and returns a line that can
    be written to a Sites file. This is called internally by functions that
    write Sites.

    Parameters
    ----------------------
    s : shephard.Site
        Site object being converted to a string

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
    # fields are cleaned of the delimiter so the file can always be read back
    line = ''
    line = line + interface_tools.clean_string(s.protein.unique_ID, delimiter) + delimiter
    line = line + str(s.position) + delimiter
    line = line + interface_tools.clean_string(s.site_type, delimiter) + delimiter
    line = line + interface_tools.clean_string(s.symbol, delimiter) + delimiter

    # note last required element has no trailing delimiter
    line = line + str(s.value) 
    
    if s.attributes:
        for k in s.attributes:

            # note the value is only cleaned of the delimiter (and newlines) - it
            # may contain colons, since the reader splits each key:value pair on 
            # the FIRST colon. The key, however, cannot contain a colon (or the
            # delimiter), so it is cleaned of both
            atrbt = interface_tools.clean_string(s.attribute(k), delimiter)
            key   = interface_tools.full_clean_string(k, delimiter)
            line = line + delimiter + f"{key}:{atrbt}"

    line = line + "\n"

    return line
