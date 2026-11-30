"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (alex.holehouse@wustl.edu, g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any, TextIO, TYPE_CHECKING, TypeAlias, cast


from shephard.exceptions import InterfaceException, ProteinException, TrackException, ProteomeException
import shephard.exceptions as shephard_exceptions
from . import interface_tools 
from shephard import general_utilities
import os
import re

if TYPE_CHECKING:
    from shephard.proteome import Proteome
    from shephard.track import Track

MAX_BAD_COUNT  = 10

# when Tracks are skipped by a writer the warning names (at most) this many
# of them, so writing a large Proteome does not flood the screen
MAX_SKIPPED_TRACKS_REPORTED = 5

# a tracks dictionary, as read from a SHEPHARD Tracks file and as taken by
# add_tracks_from_dictionary(): maps a unique_ID to a list of track
# dictionaries, each with the keys 'track_name' (str) and 'track_data' (a
# list of floats for a values track, or a list of strings for a symbols track)
TracksDictionary: TypeAlias = dict[str, list[dict[str, Any]]]


class _TracksInterface:

    def __init__(self, filename: str | os.PathLike[str], delimiter: str = '\t', mode: str = 'values', skip_bad: bool = True, preauthorized_uids: Iterable[str] | None = None) -> None:
        """
        
        Class for reading in correctly formatted tracks files for parsing 
        into a Proteome object.

        Tracks files must adhere to the following specification

            unique_ID, track_name, val_1, val_2, ...., val_n 

        where n = length of protein.

        This class allows a tracksfile to be read in and defined as either 
        a values track file, or a symbols track file, returning a tracks 
        dictionary. 

        Parameters
        ----------------
        
        filename : str
            Name of the SHEPHARD Tracks file to read.


        Other Parameters
        ----------------

        delimiter : str (default = '\\t')
            String used as a delimiter on the input file. 

        mode : str (default = 'values')
            A selector that defines the type of track file to be read. 
            Must be either 'symbols' or 'values'.

        skip_bad : bool (default = True)
            Flag that means if bad lines (lines that trigger an exception) 
            are encountered the code will just skip them. By default this is 
            true, which adds a certain robustness to file parsing, but could 
            also hide errors. Note that if lines are skipped a warning will 
            be printed (regardless of verbose flag). Note also that no more
            than MAX_BAD_COUNT (10) bad lines will be skipped - if more
            than this many bad lines are found an InterfaceException is
            raised even when skip_bad is True.

        preauthorized_uids : list of str (default = None)
            List of unique_IDs that are allowed to be added to the track
            dictionary. If None then all tracks are allowed. Avoids parsing
            lines that are not needed into the interface objects


        """

        # note we validate the mode BEFORE we start parsing. Previously this check sat
        # inside the per-line try/except, so skip_bad swallowed it and an invalid mode
        # gave you an empty dictionary and ten confusing warnings rather than an error
        if mode not in ['symbols', 'values']:
            raise InterfaceException(f"Error: mode='{mode}' passed, yet this does not match 'symbols' or 'values'")

        bad_count = 0

        # number of lines skipped because their unique_ID was not preauthorized
        # (used to warn when a file matches nothing in the Proteome)
        self.n_unmatched: int = 0

        # number of lines whose unique_ID WAS preauthorized, whether or not
        # the rest of the line could then be parsed
        self.n_matched: int = 0

        # note tracks files carry no attributes, so here the colon is a
        # perfectly valid delimiter
        interface_tools.validate_delimiter(delimiter, 'reading a tracks file', reserve_colon=False)

        content = interface_tools.read_lines(filename, 'reading a tracks file')

        # convert the preauthorized uids to a set for faster lookup
        if preauthorized_uids is not None:
            preauthorized_uids = set(preauthorized_uids)
            
        ID2track: TracksDictionary = {}

        linecount = 0
        # cycle over every line in the file
        for line in content:

            linecount = linecount + 1

            # skip comment lines
            if interface_tools.is_comment_line(line):
                continue

            # chop off lagging whitespace (and any trailing empty fields) and
            # divide up using the delimiter
            sline = interface_tools.split_line(line, delimiter)

            # a line holding nothing but delimiters (e.g. a blank row in a
            # spreadsheet export) is a blank line
            if len(sline) == 0:
                continue
            track_data: list[float] | list[str] = []
            
            # for this list 
            try:

                # extract track name and unique_id
                unique_ID = sline[0].strip()

                if len(unique_ID) == 0:
                    raise InterfaceException('unique_ID (column 1) is empty')

                # check if UID associated with this line is found in the
                # preauthorized list. If  not then skip this line
                if preauthorized_uids is not None and unique_ID not in preauthorized_uids:
                    self.n_unmatched = self.n_unmatched + 1
                    continue

                self.n_matched = self.n_matched + 1
                
                track_name = sline[1].strip()

                if len(track_name) == 0:
                    raise InterfaceException('track_name (column 2) is empty')

                if len(sline) < 3:
                    raise InterfaceException('line contains no track values/symbols')
                
                # parse track values or symbols
                if mode == 'values':

                    # for each element in sline strip whitespace and convert to a float
                    track_data = [interface_tools.parse_float(i) for i in sline[2:]]

                else:
                    # for each element in sline strip whitespace 
                    track_data = [i.strip() for i in sline[2:]]

                        
                if unique_ID in ID2track:
                    ID2track[unique_ID].append({'track_name':track_name, 'track_data':track_data})                    
                else:
                    ID2track[unique_ID] = [{'track_name':track_name, 'track_data':track_data}]
                    

            except Exception as e:

                msg = f'Failed parsing file [{filename}] on line [{linecount}].\n\nException raised: {str(e)}\n\nline printed below:\n{line}'

                # should update this to also display the actual error...
                if skip_bad and bad_count < MAX_BAD_COUNT:
                    bad_count = bad_count + 1
                    shephard_exceptions.print_warning(msg + f"\nSkipping this line (count {bad_count} of {MAX_BAD_COUNT} ...)")
                    continue
                else:
                    raise InterfaceException(msg)

        self.data: TracksDictionary = ID2track


## ------------------------------------------------------------------------
##
def __write_all_tracks_single_file(proteome: Proteome,
                                   outfile: str | os.PathLike[str],
                                   track_type: str,
                                   value_fmt: str = "%.3f",
                                   delimiter: str = '\t') -> None:
    r"""
    Internal function Function that writes all tracks associated with  
    a Proteome out to a single file. 

    See also:

        write_all_values_tracks_single_file() 
        write_all_symbols_tracks_single_file() 
    

    Parameters
    -----------

    proteome : Proteome object
        Proteome object from which the Domains will be extracted from

    outfile : str
        String that defines the name of the output file.


    Other Parameters
    ----------------

    value_fmt : str (default = "%.3f")
        Format string that will be used for values. 
        
    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\t' which is recommended to maintain compliance 
        with default `add_tracks_from_file()` function.

    
    Returns
    --------
    None
        No return type, but generates a new file with the complete 
        set of tracks from this Proteome written to disk.
        

    """
    
    interface_tools.check_proteome(proteome, 'writing a single tracks file (si_tracks)')

    # build a list of track names that are values-tracks
    tn2tt = proteome.track_names_to_track_type

    valid_names = []
    for name in tn2tt:
        if tn2tt[name] == track_type:
            valid_names.append(name)

    interface_tools.check_output_file(outfile, 'writing a single tracks file (si_tracks)')

    # validate once up front, so we fail before creating the output file
    __validate_value_fmt(value_fmt)
    interface_tools.validate_delimiter(delimiter, 'writing a single tracks file (si_tracks)', reserve_colon=False)

    # note we use a context manager here so the handle is closed even if writing
    # one of the tracks raises
    with open(outfile, 'w', encoding='utf-8') as fh:

        # cyle through each track name we designated as valid
        for t_name in valid_names:
            write_tracks(proteome, None, t_name, value_fmt, delimiter, file_handle=fh)


##############################################
##                                          ##
##     PUBLIC FACING FUNCTIONS BELOW        ##
##                                          ##
##############################################

## ------------------------------------------------------------------------
##
def add_tracks_from_file(proteome: Proteome, filename: str | os.PathLike[str], mode: str, delimiter: str = '\t', return_dictionary: bool = False, safe: bool = True, skip_bad: bool = True, verbose: bool = True) -> TracksDictionary | None:
    r"""
    Function that takes a correctly formatted shephard 'tracks' file and reads 
    all Tracks into the passed Proteome.

    Expect Track files to have the following format:

    One protein per line, where each protein has the following information:
    
    >>> Unique_ID    track_name    res1    res2    res3 .... resn

    Where ``res1``, ``res2``, ``resn`` are symbol or values to be mapped to 
    the 1st, 2nd, or nth residue. There should be the same number of res1, 2, 
    ...n entries are there are residues in the associated protein.
    
    A couple of key points here:

    - The default delimiter is tabs ('\\t') but this can be changed with 
      the delimiter argument

    - Each track must assign a value or a symbol to EVERY residue in the 
      protein
    
    Parameters
    ----------

    proteome : Proteome
        Proteome object 

    filename : str
        Name of the shephard Tracks file to read

    mode : str
        A selector that defines the type of track file to be read. 
        Must be either 'symbols' or 'values'.

    delimiter : str (default = '\\t')
        String used as a delimiter on the input file. 

    return_dictionary : bool (default = False)
        If set to true, this function will return the tracks dictionary 
        and will NOT add that dictionary to the Proteome - i.e. the function 
        basically becomes a parser for SHEPHARD-compliant tracks files. 
        Note that only lines whose unique_ID matches a protein in the 
        passed Proteome are included in the dictionary.
        
    safe : bool (default = True)
        If set to True then any exceptions raised during the Track-adding 
        process (i.e. after file parsing) are acted on. If set to False, 
        exceptions simply mean the site in question is skipped. Note if set 
        to False pre-existing tracks with the same name would be silently 
        overwritten (although this is not consider an error), while 
        overwriting will trigger an exception in safe=True. There are various 
        reasons site addition could fail (e.g. track does not match length of 
        protein) so if verbose=True then the cause of an exception is also 
        printed to screen. It is highly recommend that if you choose to use 
        safe=False you also set verbose=True. 
        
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
        adding tracks, and if none of the lines in the file match a
        protein in the Proteome.

    Returns
    -----------
    None or dict
        If return_dictionary is set to False (default) then this function 
        has no return value, but the tracks are added to the Proteome object
        passed as the first argument. If return_dictionary is set to True the 
        function returns the parsed tracks dictionary without adding the 
        newly-read tracks to the proteome.
        
    """        

    # check first argument is a Proteome
    interface_tools.check_proteome(proteome, 'add_tracks_from_file (si_tracks)')

    # check mode is valid
    general_utilities.valid_keyword('mode', mode, ['symbols','values'])
    
    # next read in the file
    tracks_interface = _TracksInterface(filename,
                                        delimiter=delimiter,
                                        mode=mode,
                                        skip_bad=skip_bad,
                                        preauthorized_uids=proteome.proteins)

    interface_tools.warn_if_nothing_matched(tracks_interface.n_unmatched, tracks_interface.n_matched, filename, verbose)
                                        

    if return_dictionary:
        return tracks_interface.data

    # finally add the domains from the dictionary generated by the DomainsInterface parser
    add_tracks_from_dictionary(proteome, tracks_interface.data, mode, safe=safe, verbose=verbose)

    # explicit, because the function returns a dictionary when return_dictionary
    # is True
    return None



## ------------------------------------------------------------------------
##
def add_tracks_from_dictionary(proteome: Proteome, tracks_dictionary: TracksDictionary, mode: str, safe: bool = True, verbose: bool = True) -> None:
    """
    Function that takes a correctly formatted Tracks dictionary and 
    will add those Tracks to the proteins in the Proteome.
    
    Track dictionaries are key-value pairs, where the key is a unique 
    ID and the value is a list of dictionaries. For each sub-dictionary, 
    there are two key-value pairs that reflect:

       * 'track_name'  : name of the track (str)

       * 'track_data'  : parsed list of floats (if expecting values) or strings (if expecting symbols) that should equal the length of the associated protein.
                       
    Parameters
    ------------

    proteome : Proteome Object
        Proteome object which tracks will be added to

    tracks_dictionary : dict
        Dictionary in which keys are unique IDs for proteins and the value 
        is a list of dictionaries, where each subdictionary has the two 
        key-value pairs:
        
        * **track_name**  : name of the track (str)
        * **track_data**  : parsed list of floats (if expecting values) or strings (if expecting symbols) that should equal the length of the associated protein.
                            
    mode : str
        A selector that defines the type of Tracks in the dictionary.
        Must be either 'symbols' or 'values'.

    safe : bool (default = True)
        If set to True then any exceptions raised during the track-adding 
        process are acted on. If set to False, exceptions simply mean the 
        Track in question is skipped. Note if set to False, pre-existing 
        Tracks with the same name would be silently overwritten (although 
        this is not consider an error), while overwriting will trigger an 
        exception in safe=True. There are various reasons Track addition 
        could fail (length does not match the protein etc) and so if 
        verbose=True then the cause of an exception is also printed to 
        screen. It is highly recommend that if you choose to use 
        safe=False you also set verbose=True. 

    verbose : boolean (default = True)
        Flag that defines how 'loud' output is. Will warn about errors on 
        adding tracks.
        
    Returns
    -----------
    None
        No return value, but tracks are added to the Proteome object 
        passed as the first argument.
        
    """
        
    # check first argument is a proteome
    interface_tools.check_proteome(proteome, 'add_tracks_from_dictionary (si_tracks)')

    # check mode is valid
    general_utilities.valid_keyword('mode', mode, ['symbols','values'])

    # check the dictionary is correctly structured before we add anything,
    # so malformed input fails cleanly rather than part-way through
    interface_tools.check_annotation_dictionary(tracks_dictionary, ['track_name', 'track_data'], 'add_tracks_from_dictionary (si_tracks)')
    
    # iterate the (typically smaller) dictionary rather than every protein
    # in the proteome; protein() is an O(1) dict lookup
    # the names of the Tracks each protein had before this call, so the
    # Tracks it adds can be removed again if a later Track cannot be added
    # (see below)
    track_names_before: dict[str, set[str]] = {}

    for unique_ID in tracks_dictionary:

        protein = proteome.protein(unique_ID, safe=False)
        if protein is None:
            continue

        for track in tracks_dictionary[unique_ID]:

            # get the track name and vector info
            track_name = track['track_name']
            track_data = track['track_data']

            # add the track as either values or symbols depending
            # on what was provided
            try:
                if protein.unique_ID not in track_names_before:
                    track_names_before[protein.unique_ID] = set(protein.track_names)

                if mode == 'values':
                    protein.add_track(track_name, values=track_data, safe=safe)
                else:
                    protein.add_track(track_name, symbols=track_data, safe=safe)

            # if an ProteinException was raised when trying to add a track some
            # anticipated error occurred. Note a ProteomeException is raised if
            # the track name is already used for a different track type
            except (ProteinException, TrackException, ProteomeException) as e:

                msg=f'- skipping track at {track_name} on {protein}'
                if safe:

                    # remove the Tracks this call has already added, so a Track
                    # that cannot be added part-way through does not leave the 
                    # Proteome half-annotated (re-running after fixing the problem
                    # would otherwise fail, because the earlier Tracks already 
                    # exist). With safe=True no existing Track can have been 
                    # over-written, so every Track a protein did not have before
                    # was added by this call
                    for annotated_unique_ID in track_names_before:
                        annotated_protein = proteome.protein(annotated_unique_ID)
                        for added_track_name in annotated_protein.track_names:
                            if added_track_name not in track_names_before[annotated_unique_ID]:
                                annotated_protein.remove_track(annotated_protein.track(added_track_name))

                    msg=f'- unable to add track {track_name} on {protein} (no tracks were added)'
                    shephard_exceptions.print_and_raise_error(msg, e)
                else:
                    if verbose:
                        shephard_exceptions.print_warning(f'{msg}: {e}')
                    continue





## ------------------------------------------------------------------------
##
def write_all_tracks_separate_files(proteome: Proteome,
                     outdirectory: str | os.PathLike[str] = '.',
                     value_fmt: str = "%.3f",
                     delimiter: str = '\t') -> None:

    """
    Function that writes all tracks associated with a proteome out to seperate
    files. This may be preferable in some situations, but in others maybe only
    a subset of tracks are requested, for which write_tracks() would be good, 
    or alternatively you want all tracks in a single file, in which case
    write_all_values_tracks_single_file() or write_all_symbols_tracks_single_file() would be the way to go.

    The the output filenames are defined as:
        
    > `shephard_track_<trackname>.tsv`
    
    and are written to the outdirectory, which must already exist. Any
    characters in a track name that cannot safely be used in a filename
    (e.g. '/') are replaced with an underscore in the filename (the track
    name written inside the file is unchanged).

    Because track files MUST be written as one per track_name, this 
    function is equivalent to cycling through each unique track name 
    and writing it out sequentially. 
    
    Parameters
    -----------

    proteome :  Proteome object
        Proteome object from which the Domains will be extracted from

    outdirectory : str (default = '.')
        String that defines the output directory. By default sets to the 
        present working directory.

    value_fmt : str (default = "%.3f")
        Format string that will be used for values. Default = "%.3f"
        
    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is '\t' Which is recommended to maintain compliance with 
        default `add_tracks_from_file()` function.
    
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        Domains from this Proteome written to disk.

    """

    interface_tools.check_proteome(proteome, 'write_all_tracks_separate_files (si_tracks)')

    if not isinstance(outdirectory, (str, os.PathLike)) or not os.path.isdir(outdirectory):
        raise InterfaceException(f'write_all_tracks_separate_files (si_tracks): outdirectory [{outdirectory}] is not an existing directory')

    # work out every filename BEFORE writing anything. A Track name is made 
    # safe to use as a filename by replacing characters, so two different 
    # names can end up with the same filename (as can names that differ only
    # in case, on a case-insensitive filesystem), and the second Track's 
    # file would then silently replace the first
    outnames: dict[str, str] = {}
    lowercase_outname_to_track_name: dict[str, str] = {}

    for t_name in proteome.unique_track_names:

        # a track name like 'disorder/metapredict' would otherwise be
        # interpreted as a (probably non-existent) sub-directory
        safe_name = re.sub(r'[^A-Za-z0-9._\-]', '_', t_name)
        outname = os.path.join(outdirectory, f"shephard_track_{safe_name}.tsv")

        if outname.lower() in lowercase_outname_to_track_name:
            raise InterfaceException(f'write_all_tracks_separate_files (si_tracks): tracks [{lowercase_outname_to_track_name[outname.lower()]}] and [{t_name}] would both be written to [{outname}], so no files were written. Use write_tracks() to write each of these tracks to a filename of your choosing')

        lowercase_outname_to_track_name[outname.lower()] = t_name
        outnames[t_name] = outname

    for t_name in outnames:
        write_tracks(proteome, outnames[t_name], t_name, value_fmt, delimiter)


## ------------------------------------------------------------------------
##
def write_all_values_tracks_single_file(proteome: Proteome,
                                 outfile: str | os.PathLike[str],
                                 value_fmt: str = "%.3f",
                                 delimiter: str = '\t') -> None:
    r"""
    Function that writes all tracks associated with a Proteome out to a single
    file. This may be preferable in some situations, but in others maybe only
    a subset of tracks are requested, for which write_tracks() would be good, 
    or alternatively you want all tracks in seperate files, in which case
    write_all_tracks_separate_files() would be the way to go.
        
    Parameters
    -----------

    proteome :  Proteome object
        Proteome object from which the Domains will be extracted from

    outfile : str
        String that defines the name of the output file.

    value_fmt : str (default = "%.3f")
        Format string that will be used for values. Default = "%.3f"
        
    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default 
        is '\t' Which is recommended to maintain compliance with default 
        `add_tracks_from_file()` function.
    
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of tracks
        from this Proteome written to disk.


    """

    return __write_all_tracks_single_file(proteome, outfile, 'values', value_fmt, delimiter)

## ------------------------------------------------------------------------
##
def write_all_symbols_tracks_single_file(proteome: Proteome,
                                 outfile: str | os.PathLike[str],
                                 value_fmt: str = "%.3f",
                                 delimiter: str = '\t') -> None:
    r"""
    Function that writes all tracks associated with a Proteome out to a single
    file. This may be preferable in some situations, but in others maybe only
    a subset of tracks are requested, for which write_tracks() would be good, 
    or alternatively you want all tracks in seperate files, in which case
    write_all_tracks_separate_files() would be the way to go.
        
    Parameters
    -----------

    proteome :  Proteome object
        Proteome object from which the Domains will be extracted from

    outfile : str
        String that defines the name of the output file.

    value_fmt : str (default = "%.3f")
        Format string that will be used for values.
            
    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default
        is '\t' Which is recommended to maintain compliance with default 
        `add_tracks_from_file()` function.
    
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        tracks from this proteome written to disk.


    """
    return __write_all_tracks_single_file(proteome, outfile, 'symbols', value_fmt, delimiter)



## ------------------------------------------------------------------------
##
def write_tracks(proteome: Proteome, filename: str | os.PathLike[str] | None, track_name: str, value_fmt: str = "%.3f", delimiter: str = '\t', file_handle: TextIO | None = None) -> None:
    r"""
    Function that writes out a specific track to file in a standardized 
    format. Note that because track files are inevitably quite big default 
    behaviour is to only write out a single track file at a time (i.e. 
    unlike write_domains or write_sites where ALL domains or all sites are
    - by default - written out, here ONLY a single type of track, defined
    by track_name, can be written.

    To write ALL the tracks from a Proteome, see 
    write_all_values_tracks_single_file(), 
    write_all_symbols_tracks_single_file() or 
    write_all_tracks_separate_files().

    Note that a symbols track with an empty (or whitespace-only) symbol 
    cannot be read back in from a Tracks file, so is not written. Such a 
    track is skipped, every other track is still written, and a warning 
    reports how many tracks were skipped (and which). To write such a track
    replace the empty symbols with a placeholder (e.g. '-').
    
    Parameters
    -----------
    proteome :  Proteome object
        Proteome object from which the Domains will be extracted from

    filename : str
        Filename that will be used to write the new Domains file

    track_name : str
        Name of the track to be written out.

    value_fmt : str (default = "%.3f")
        Format string that will be used for values. Default = "%.3f". Note 
        that this is not a smart value so if the actual value used means 
        that %.3f looses all meaning this will not trigger a warning, so, 
        be careful!
        
    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default 
        is '\t' which is recommended to maintain compliance with default 
        `add_tracks_from_file()` function.

    file_handle : filehandle (_io.TextIOWrapper) or None
        If passed, output is written to this handle rather than to a new 
        file. The filename variable is ignored in this case.
        
    
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        Domains from this Proteome written to disk.

    """

    interface_tools.check_proteome(proteome, 'write_tracks (si_tracks)')
    interface_tools.validate_delimiter(delimiter, 'write_tracks (si_tracks)', reserve_colon=False)
    __validate_value_fmt(value_fmt)

    if file_handle is None and filename is None:
        raise InterfaceException('write_tracks() requires either a filename or a file_handle to be passed')

    # if we were handed a file handle we write into it and leave closing it to the
    # caller. If not, we own the handle, so use a context manager to ensure it is
    # closed even if writing raises
    if file_handle is not None:
        __write_tracks_to_handle(proteome, file_handle, track_name, delimiter, value_fmt)
    else:
        # the casts tell the type checker that filename is not None, which we
        # know because there is no file_handle (see the check above)
        interface_tools.check_output_file(cast(str | os.PathLike[str], filename), 'write_tracks (si_tracks)')
        with open(cast(str | os.PathLike[str], filename), 'w', encoding='utf-8') as fh:
            __write_tracks_to_handle(proteome, fh, track_name, delimiter, value_fmt)


## ------------------------------------------------------------------------
##
def __validate_value_fmt(value_fmt: str) -> None:
    """
    Internal function that checks a value_fmt string can be used to write
    Track values. This is not foolproof, but at least validates that the 
    string formats a float into something that parses back to the same
    float, which is a necessary requirement for Track values to be read 
    back in again by SHEPHARD.

    Parameters
    ----------------------
    value_fmt : str
        Format string (e.g. "%.3f") to be checked.

    Returns
    --------------
    None
        No return value, but raises an InterfaceException if value_fmt is
        not usable.

    """
    try:
        a = value_fmt % (1.5)
        ok = float(a) == 1.5
    except (TypeError, ValueError):
        ok = False

    if not ok:
        raise InterfaceException(f'Invalid value_fmt passed [{value_fmt!s}]; this must be a %-style format string for a single float (e.g. "%.3f")')


## ------------------------------------------------------------------------
##
def __write_tracks_to_handle(proteome: Proteome, fh: TextIO, track_name: str, delimiter: str, value_fmt: str) -> None:
    """
    Internal function that writes every Track matching track_name in the passed
    Proteome into an already-open file handle.

    Parameters
    ----------------------
    proteome : shephard.proteome.Proteome
        Proteome from which the Tracks are taken

    fh : file handle
        Open, writable file handle

    track_name : str
        Name of the Track to be written

    delimiter : str
        Character (or characters) used to separate between fields

    value_fmt : str
        Format string that will be used for values

    Returns
    --------------
    None
        No return type, but writes to the passed file handle. A Track that 
        cannot be written (see __build_track_line()) is skipped, and a 
        warning that reports the skipped Tracks is printed.

    """

    skipped_tracks: list[Track] = []

    for protein in proteome:

        # try and extract out the track in question
        t = protein.track(track_name, safe=False)
        if t is not None:

            # construct an outstring from the track
            outstring = __build_track_line(t, delimiter, value_fmt)

            if outstring is None:
                skipped_tracks.append(t)
                continue

            fh.write(outstring)

    __warn_about_skipped_tracks(skipped_tracks)


## ------------------------------------------------------------------------
##
def __build_track_line(t: Track, delimiter: str, value_fmt: str) -> str | None:
    """
    Internal function that takes a Track object and returns a line that can
    be written to a Track file. This is called internally by functions that
    write Tracks.

    Parameters
    ----------------------
    t : shephard.Track
        Track object being converted to a string

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. 
        Default is the tab character ('\\t'), which is recommended to 
        maintain compliance with default SHEPHARD file-reading functions.     

    value_fmt : str
        Format string that will be used for values

    Returns
    --------------
    str or None
        Returns a string that is ready to be written to file, or None if 
        the Track cannot be written. The one case where a Track cannot be
        written is a symbols Track with an empty (or whitespace-only) 
        symbol; the caller is expected to skip such a Track and report it 
        (see __warn_about_skipped_tracks()).

    """

    # note the free-text fields are cleaned of the delimiter so the file can
    # always be read back in
    unique_ID = interface_tools.clean_string(t.protein.unique_ID, delimiter)
    track_name = interface_tools.clean_string(t.name, delimiter)

    # build the line, taking care NOT to leave a trailing delimiter - if we do, a
    # non-whitespace delimiter leaves an empty final field when the file is read
    # back in (float('') in values mode, or a spurious extra symbol). Note that
    # domains and sites already avoid this
    if t.values is not None:
        track_elements = [f"{value_fmt % v}" for v in t.values]
    else:

        # symbols are free text so, like every other free-text field, they
        # are cleaned of the delimiter (and newlines). The cast tells the
        # type checker that the symbols are not None, which we know because a
        # Track with no values always has symbols
        track_elements = [interface_tools.clean_string(v, delimiter) for v in cast(list[str], t.symbols)]

        # an empty (or whitespace-only) symbol cannot be stored in a Tracks 
        # file: the reader strips whitespace from every symbol and drops 
        # empty fields from the end of a line, so the Track would come back
        # with different symbols, or too short to be added at all. We skip 
        # the Track (rather than raise) so one such Track does not stop 
        # everything else from being written
        if any(len(element.strip()) == 0 for element in track_elements):
            return None

    out_string = delimiter.join([unique_ID, track_name] + track_elements)

    return out_string + "\n"


## ------------------------------------------------------------------------
##
def __warn_about_skipped_tracks(skipped_tracks: list[Track]) -> None:
    """
    Internal function that prints a single warning reporting the Tracks a 
    writer skipped because they hold an empty (or whitespace-only) symbol. 
    The warning says how many Tracks were skipped, and names the first few.

    Parameters
    ----------------------
    skipped_tracks : list of shephard.Track
        The Tracks that were skipped. If the list is empty nothing is 
        printed.

    Returns
    --------------
    None
        No return type, but prints a warning if any Tracks were skipped.

    """

    if len(skipped_tracks) == 0:
        return

    reported = [f'[{t.name}] in protein [{t.protein.unique_ID}]' for t in skipped_tracks[:MAX_SKIPPED_TRACKS_REPORTED]]

    n_not_reported = len(skipped_tracks) - len(reported)
    if n_not_reported > 0:
        reported.append(f'and {n_not_reported} more')

    shephard_exceptions.print_warning(f'{len(skipped_tracks)} symbols track(s) were NOT written because they contain an empty (or whitespace-only) symbol, which cannot be read back in from a Tracks file. Replace these symbols with a placeholder (e.g. "-") to write these tracks. Skipped: ' + ', '.join(reported))
                    

## ------------------------------------------------------------------------
##
def write_tracks_from_list(track_list: Iterable[Track], filename: str | os.PathLike[str], value_fmt: str = "%.3f", delimiter: str = '\t') -> None:
    r"""
    Function that writes out tracks to a SHEPHARD tracks file from a list
    of Track objects. 

    Note that attributes are converted to a string, which for simple 
    attributes is reasonable but is not really a viable stratergy for 
    complex objects, although this will not yeild and error.

    Note also that a single track file cannot have both values and
    symbols tracks, and this is checked first 

    Note that a symbols track with an empty (or whitespace-only) symbol 
    cannot be read back in from a Tracks file, so is not written. Such a 
    track is skipped, every other track is still written, and a warning 
    reports how many tracks were skipped (and which). To write such a track
    replace the empty symbols with a placeholder (e.g. '-').
            
    Parameters
    -----------

    track_list : List of Track objects
        List of track objects which will be written

    filename : str
        Filename that will be used to write the new tracks file

    value_fmt : str (default = "%.3f")
        Format string that will be used for values. Default = "%.3f". Note 
        that this is not a smart value so if the actual value used means 
        that %.3f looses all meaning this will not trigger a warning, so, 
        be careful!

    delimiter : str (default = '\\t')
        Character (or characters) used to separate between fields. Default is 
        '\\t' which is recommended to maintain compliance with default 
        `add_tracks_from_file()` function
       
    Returns
    --------
    None
        No return type, but generates a new file with the complete set of 
        tracks from this proteome written to disk.

    """

    interface_tools.validate_delimiter(delimiter, 'write_tracks_from_list (si_tracks)', reserve_colon=False)
    interface_tools.check_output_file(filename, 'write_tracks_from_list (si_tracks)')

    # note this also converts a generator to a list, since we pass over the
    # Tracks more than once
    track_list = interface_tools.as_list(track_list, 'write_tracks_from_list (si_tracks)', 'Track objects')

    # first check if items in the list are track objects
    for t in track_list:
        interface_tools.check_track(t, 'write_tracks_from_list')

    ## START OF SANITY CHECKING FOR CONSISTENT TRACK TYPES
    ##
    ## The code below checks all tracks in the list are consistent, i.e.
    ## that they are ALL symbol or ALL value tracks
    ##

    # nothing to do if we were passed an empty list, but we still create the (empty)
    # file so behaviour matches write_domains_from_list() and write_sites_from_list()
    if len(track_list) == 0:
        with open(filename, 'w', encoding='utf-8'):
            pass
        return

    # if none then this must be a symbol track
    if track_list[0].values is None:
        symbol = True
        values = False

    # else this must be a value track
    else:
        symbol = False
        values = True
        
    # make sure all tracks are consistent!
    for t in track_list:
        if symbol:
            if t.values is not None:
                raise InterfaceException(f'First track [{track_list[0]}] was a symbols track, yet track {t} is a values track. All tracks in the list must be the same type')

        if values:
            if t.symbols is not None:
                raise InterfaceException(f'First track [{track_list[0]}] was a values track, yet track {t} is a symbols track. All tracks in the list must be the same type')
            
    ## END OF SANITY CHECKING FOR CONSISTENT TRACK TYPES


    __validate_value_fmt(value_fmt)
            
    skipped_tracks: list[Track] = []

    with open(filename, 'w', encoding='utf-8') as fh:

        # for each track in the list
        for t in track_list:

            # build a line 
            # if the passed parameter track_types is being
            # used
            outstring = __build_track_line(t, delimiter, value_fmt)

            # a Track that cannot be written is skipped (and reported below)
            if outstring is None:
                skipped_tracks.append(t)
                continue

            fh.write(outstring)

    __warn_about_skipped_tracks(skipped_tracks)

    


