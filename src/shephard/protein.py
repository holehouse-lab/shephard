"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (alex.holehouse@wustl.edu, g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from typing import TYPE_CHECKING, Any, Literal, overload

from . import exceptions
from . import sequence_utilities
from .domain import Domain 
from .site import Site
from .track import Track
from .exceptions import ProteinException
from .import general_utilities
from .interfaces.interface_tools import check_annotation_dictionary

if TYPE_CHECKING:
    from .proteome import Proteome


# <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
# Class that defines a protein entry
#
class Protein:
    
    def __init__(self, seq: str, name: str, proteome: Proteome, unique_ID: str, attributes: dict[str, Any] | None = None) -> None:
        
        """
        Protein objects are the parent object to all sequence-based information. 
        Protein objects are explicitly associated with several different types 
        of objects:
                
        * **tracks** - Vectorial information that maps to each residue and 
                       contains some set of information. A protein can have 
                       multiple tracks, but there must be a one-to-one mapping 
                       for sequence to track.
        
        * **domains** - Information on a single contiguous region in the 
                        protein. A protein can have multiple domains.
        
        * **sites** - Information associated with a single amino acid site.  
                      A protein can have multiple sites.
        
        * **attributes** - Protein-specific information associated.
        
        Parameters
        ------------
        
        seq : str
            Amino acid sequence for the protein. No validation is performed. 
        
        name : str
            Some sort of name-based identifier for the protein. Can be 
            anything - is not used internally so no restraints, but could be 
            used by other bits of analysis. 

        proteome : shephard.proteome.Proteome
            The Proteome this protein belongs to. Proteins are normally 
            created by a Proteome (e.g. via Proteome.add_protein()) rather 
            than directly.
        
        unique_ID : str 
            The unique_ID should be a short unique identifier. When added to 
            a Proteome the Proteome object ensures the unique_ID is unique with 
            respect to that Proteome. 
        
            We HIGHLY recommend using the uniprot accession number, as this meets 
            the requirement of a unique ID as well as allowing effective 
            cross-refering from other databases.
        
        attributes : dict (default = None)
            The attributes provides a key-value pairing for arbitrary information.
            This could include gene names, different types of identifies, protein 
            copy number, a set of protein partners, or anything else one might 
            wish to associated with the protein as a whole. 
        
        Returns
        ---------
        Proteine object (constructor)
        
        Raises
        ----------
        shephard.exceptions.ProteinException
        
        """
        
        # define internal attributes that are then accessed via @properties 
        self._name: str = name
        self._sequence: str = "-" + seq # the '-' at the start fixes our indexing woes
        self._unique_ID: str = unique_ID
        self._proteome: Proteome = proteome

        self._len: int = len(seq) # protein length
        self._true_len: int = len(self._sequence) # length of string the protein is in

        general_utilities.variable_is_dictionary(attributes, ProteinException, f'attributes argument passed to protein {self._name} is not a dictionary', or_none=True)

        # every attribute name must be one that can be written to (and read back
        # from) a SHEPHARD file
        general_utilities.check_attribute_names_can_be_written(attributes, ProteinException)

        # note we take a (shallow) copy so Proteins built from the same
        # attributes dictionary do not end up sharing (and mutating) it
        # (attribute names only need to be hashable, hence the Any keys)
        self._attributes: dict[Any, Any]
        if attributes is None:
            self._attributes  = {}
        else:
            self._attributes  = dict(attributes)


        # initialize the empty dictionaries for the set of sites, domains and tracks
        self._sites: dict[int, list[Site]]   = {}
        self._domains: dict[str, Domain] = {}
        self._tracks: dict[str, Track]  = {}

        # the domains by type and sites by type dictionaries are only built IF we request
        # domains or sites by type. This provides a mode of conditional memoization, so at 
        # least within a single session we do not have to search through domains and sites
        # multiple times to find a specific type
        self._domains_by_type: dict[str, list[Domain]] = {}
        self._sites_by_type: dict[str, list[Site]] = {}



    ## ------------------------------------------------------------------------
    ##
    @property
    def unique_ID(self) -> str:
        """
        Returns the protein's unique_ID

        Returns
        ---------------
        str
            Returns the protein's unique_ID

        """
        return self._unique_ID



    ## ------------------------------------------------------------------------
    ##
    @property
    def name(self) -> str:
        """
        Returns the protein name.

        Returns
        ---------------
        str
            Returns a string that corresponds to the region of interest
        """

        return self._name



    ## ------------------------------------------------------------------------
    ##
    @property
    def proteome(self) -> Proteome:
        """
        Returns the Proteome object this protein is associated with.

        Returns
        --------
        Proteome 
            Returns a Proteome object that contains this Protein.

        """
        return self._proteome




    ###################################
    ##                               ##
    ##      SEQUENCE FUNCTIONS       ##
    ##                               ##
    ###################################

    ## ------------------------------------------------------------------------
    ##
    def residue(self, position: int) -> str:
        """
        Function that returns the natural residue found at a given position.

        Parameters
        ----------
        position : int
            Position of interest.

        Returns
        ----------
        str
            Returns a single character that corresponds to the string of 
            interest.

        """
        
        # validates (and casts to int) the position
        position = self._check_position_is_valid(position)

        return self._sequence[position]



    ## ------------------------------------------------------------------------
    ##
    @property
    def sequence(self) -> str:
        """
        Returns the protein amino acid sequence as a Python string (str). 
        Recall that in strings indexing occurs from 0 and is non-inclusive. 
        For proteins/biology indexing is from 1 and is inclusive.
                
        i.e. for sequence 'MAPSTA...' real/biological indexing of region 
        1-3 would give you 'MAP' while Python's indexing would give you 'AP'.
        
        As a result BEWARE if using the raw sequence for analysis! The Protein 
        class provides a ``get_sequence_region()``, ``get_sequence_context()`` and 
        analogous functions for tracks that allow you to use normal indexing to 
        select ranges or regions around a specific point. We suggest this is a 
        safer way to extract vectorial information.

        Returns
        --------
        str 
            Amino acid sequence associated with the protein.

        """
        return self._sequence[1:]



    ## ------------------------------------------------------------------------
    ##
    def get_sequence_region(self, start: int, end: int) -> str:
        """
        Function that allows a region of the sequence to be extracted out.

        Parameters
        ---------------
        start : int
            Start position for region

        end : int
            End position for region (note this is inclusive)

        Returns
        ---------------
        str
            Returns a string that corresponds to the region of interest

        """

        # validate passed range
        start = self._check_position_is_valid(start, helper_string=f'Invalid sequence start position [{start}]. Sequence runs between 1 and {self._len}')
        end = self._check_position_is_valid(end, f'Invalid sequence end position [{end}]. Sequence runs between 1 and {self._len}')

        if start > end:
            raise ProteinException(f'Invalid sequence region: start [{start}] is after end [{end}]')
            
        # note +1 because we're inclusive with positions
        return self._sequence[start:end + 1]



    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sequence_context(self, position: int, offset: int = ..., return_indices: Literal[False] = ...) -> str: ...

    @overload
    def get_sequence_context(self, position: int, offset: int = ..., *, return_indices: Literal[True]) -> tuple[str, int, int]: ...

    @overload
    def get_sequence_context(self, position: int, offset: int = ..., return_indices: bool = ...) -> str | tuple[str, int, int]: ...

    def get_sequence_context(self, position: int, offset: int = 5, return_indices: bool = False) -> str | tuple[str, int, int]:
        """
        Function that allows a local region of the sequence centered on a 
        specific position to be extracted, including +/- an offset border 
        that intelligently truncates if the offset would extend outside the 
        sequence region.

        Parameters
        ---------------
        position : int
            Position for which we'll interrogate the local sequence

        offset : int (default = 5)
            Plus/Minus offset used to investigate the region around the 
            position. Note that an offset is symmetrical around the position. 
            
        return_indices : bool (default = False)
            Flag which, if set to true, means this function returns a TUPLE 
            where position 0 is the string corresponding to the region of 
            interest, position 1 is the start index (in normal SHEPHARD            
            indexing, i.e. starting from 1) and position 2 is the end index 
            (in normal SHEPHARD indexing).

        Returns
        ---------------        
        str, (str, int, int)
            If return_indices is set to False, this just returns a string 
            that corresponds to the region of interest.

            If return_indices is set to True, this just returns a string 
            that corresponds to the region of interest, as well as the start 
            and end positions that are inclusive in the sequence indexing 
            from 1.
        """
        
        # sanity check position input
        position = self._check_position_is_valid(position, helper_string=f'Sequence position {position} is outside of protein limits (1-{len(self)})')
        
        # compute start/end of context according to the offset. Note an
        # invalid (e.g. negative) offset raises a UtilitiesException, which we
        # re-raise as a ProteinException for consistency
        try:
            (p1, p2) = sequence_utilities.get_bounding_sites(position, offset, self._len)
        except exceptions.UtilitiesException as e:
            raise ProteinException(str(e)) from e

        # note +1 because we're inclusive with positioning here (and index from 1)
        if return_indices:
            return (self._sequence[p1:p2 + 1], p1, p2)
        else:
            return self._sequence[p1:p2 + 1]



    ## ------------------------------------------------------------------------
    ##
    def check_sequence_is_valid(self) -> bool:
        """
        Function that checks if the current protein sequence is valid 
        (i.e. consists of only the standard 20 amino acids).
        
        Returns
        ---------------
        bool
            Returns True if all residues are in the standard 20 amino 
            acids, and False if not.
        
        """

        # recal we start at +1 to discard the leading '-' used to ensure we can use
        # real-world indexing
        for i in self._sequence[1:]:
            if i not in general_utilities.STANDARD_AAs:
                return False
        return True


    ## ------------------------------------------------------------------------
    ##
    @overload
    def convert_to_valid(self, copy: Literal[False] = ..., safe: bool = ...) -> None: ...

    @overload
    def convert_to_valid(self, copy: Literal[True], safe: bool = ...) -> str: ...

    @overload
    def convert_to_valid(self, copy: bool, safe: bool = ...) -> str | None: ...

    def convert_to_valid(self, copy: bool = False, safe: bool = True) -> str | None:
        """
        Function that converts non-standard amino acid residues to  
        standard ones and applies this version to the Protein's 
        sequence.

        Specifically:

        ``B -> N``

        ``U -> C``

        ``X -> G``

        ``Z -> Q``

        ``* -> <empty string>``

        ``- -> <empty string>``

        By default this alters the underlying sequence. If you wish to 
        return a copy of the altered sequence instead set copy=True. 
        Otherwise the underlying sequence is changed. Note that removing 
        the ``*`` and ``-`` characters will change the sequence length which
        could cause major issues as none of the internal position-specific
        references will automatically update. Note that if safe=True such 
        changes will trigger an exception.

        Parameters
        ---------------
        copy : bool (default = False)
            Boolean flag - if set to true a copy of the updated sequence is 
            returned and the Protein's sequence is NOT altered. If False 
            then the Protein's sequence is altered and the function returns 
            None.
        
        safe : bool (default = True)
            Boolean flag that defines how to respond if an update changes 
            the sequence length. If set to true, a change that alters the 
            sequence length will trigger an exception, if False it will 
            continue unannounced. Note this only applies when copy=False,
            since when copy=True the Protein itself is never changed.

        Returns
        ---------------
        None, str
            If copy = False then no return value is provided. If copy = True 
            then the function returns a string.
        """

        # operate on the user-facing sequence; this explicitly excludes the
        # leading '-' sentinel that is stored internally for 1-based indexing.
        # (Including the sentinel previously made the length-change check
        # always fire, and meant copy=False never wrote anything back.)
        s = self.sequence

        old_len = len(s)

        # systematically replace common  'non-canonical' one-letter codes
        # with acceptable codes. Code explanations from
        # https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE_TYPE=BlastDocs&DOC_TYPE=BlastHelp
        s = s.replace('B','N') # B = N/E
        s = s.replace('U','C') # U = selenocysteine
        s = s.replace('X','G') # X = Any
        s = s.replace('Z','Q') # Z = Q/D
        s = s.replace('*','')  # * = stop
        s = s.replace('-','')  # - = gap

        if safe and not copy:
            if len(s) != old_len:
                raise ProteinException('When altering the sequence to remove invalid characters the sequence length changed. This will invalidate positional attributes, such as sites and domains, as these are not automatically updated!')

        if copy:
            return s
        else:
            # alter the underlying sequence, preserving the leading sentinel
            # and keeping the cached length bookkeeping consistent
            self._sequence = "-" + s
            self._len = len(s)
            self._true_len = len(self._sequence)
            return None


    ## ------------------------------------------------------------------------
    ##
    def _check_position_is_valid(self, position: int, helper_string: str | None = None) -> int:
        """
        Internal function that tests that a passed position is valid in the
        given protein.

        The helper-string allows the exception raised to be customized.

        Parameters
        ---------------
        position : int 
            A position in question.

        helper_string : str
            A customizable string that can be passed should an error be
            raised.

        Returns
        -----------
        int
            If the position falls within the protein sequence the position
            is returned as an int (so e.g. np.int64(5) or 5.0 become 5), 
            otherwise an exception is raised. Note that non-integer 
            positions (e.g. 2.5, NaN, None or 'abc') also raise a 
            ProteinException.

        """

        # validates the type (raising a ProteinException for things like
        # 2.5, NaN, None or 'abc' rather than letting a raw TypeError or
        # ValueError escape, or silently truncating 2.5 to 2)
        position = general_utilities.cast_position(position, ProteinException)

        # recal we're operating in a 1-indexed space
        if sequence_utilities.inside_region(1, self._len, position):
            return position
        else:
            if helper_string:                
                raise ProteinException(helper_string)
            else:
                raise ProteinException(f'Position {position} falls outside of sequence (1-{self._len})')


    ## ------------------------------------------------------------------------
    ##
    def _check_range_is_valid(self, start: int, end: int, wiggle: int = 0) -> tuple[int, int, int]:
        """
        Internal function that validates a start/end range (and a wiggle
        value) passed to one of the range-based selector functions, and 
        returns them as ints.

        Parameters
        ---------------
        start : int 
            Start position of the range (inclusive).

        end : int 
            End position of the range (inclusive).

        wiggle : int (default = 0)
            Non-negative integer that extends the range at both ends.

        Returns
        -----------
        tuple of int
            (start, end, wiggle) cast to ints. Raises a ProteinException if 
            start or end fall outside the protein, if start > end, or if 
            wiggle is not a non-negative integer.

        """

        start = self._check_position_is_valid(start, helper_string=f'Sequence region start [{start}] falls outside of the sequence (1-{self._len})')
        end = self._check_position_is_valid(end, helper_string=f'Sequence region end [{end}] falls outside of the sequence (1-{self._len})')

        if start > end:
            raise ProteinException(f'Invalid sequence region: start [{start}] is after end [{end}]')

        wiggle = general_utilities.cast_position(wiggle, ProteinException, name='wiggle')
        if wiggle < 0:
            raise ProteinException('Passed a wiggle value less than 0')

        return (start, end, wiggle)


    
    ###################################
    ##                               ##
    ##     ATTRIBUTE FUNCTIONS       ##
    ##                               ##
    ###################################


    ## ------------------------------------------------------------------------
    ##
    @property
    def attributes(self) -> list[Any]:
        """
        Provides a list of the keys associated with every 
        attribute associated with this protein.
        

        Returns
        -------
        list
            returns a list of the attribute keys associated with the 
            protein. 


        """
        return list(self._attributes.keys())



    ## ------------------------------------------------------------------------
    ##
    def attribute(self, name: str, safe: bool = True) -> Any:

        """
        Function that returns a specific attribute as defined by the name. 

        Recall that attributes are name : value pairs, where the 'value' 
        can be anything and is user defined. This function will return 
        the value associated with a given name.
        
        Parameters
        ----------------
        name : str
             The attribute name. A list of valid names can be found by 
             calling the ``<Protein>.attributes`` (which returns a 
             list of the valid names).
             

        safe : bool (default = True)
            Flag which if true will throw an exception if the requested 
            attribute is missing. If False, None is returned instead.
                        
        Returns
        ---------
        Unknown 
            Will either return whatever was associated with that attribute 
            (which could be anything) or None if that attribute is missing.
                    
        """

        # if name is in the _attributes dictionary the  return
        if general_utilities.is_hashable(name) and name in self._attributes:
            return self._attributes[name]
        else:

            # else if safe was passed raise an exception if that attribute was missing
            if safe:
                raise ProteinException(f'Requesting attribute [{name}] from protein [{self!s}] but this attribute has not been assigned') 

            # if safe not passed just return None
            else:
                return None
                


    ## ------------------------------------------------------------------------
    ##
    def add_attribute(self, name: str, val: Any, safe: bool = True) -> None:
        """
        Function that adds an attribute. Note that if safe is true, this 
        function will raise an exception if the attribute is already 
        present. If safe=False, then an existing value will be overwritten.

        Parameters
        ----------------

        name : str
            The parameter name that will be used to identify it. Cannot be
            empty, or start or end with whitespace, as such a name could
            not be read back from a SHEPHARD file.

        val : <anything>
            An object or primitive we wish to associate with this 
            attribute.

        safe : bool (default = True)
            Flag which if True with throw an exception if an 
            attribute with the same name already exists, otherwise the 
            newly introduced attribute will overwrite the previous 
            one.
            
        Returns
        ---------
            None - but adds an attribute to the calling object

        """

        if safe:
            if general_utilities.is_hashable(name) and name in self._attributes:
                raise ProteinException(f"Trying to add attribute [{name}={val}] to protein [{self!s}] but this attribute is already set.\nPossible options are: {self._attributes.keys()!s}")
                
        # attributes are stored in a dictionary, so the name must be hashable
        if not general_utilities.is_hashable(name):
            raise ProteinException(f'An attribute name must be hashable (e.g. a string), but got an object of type [{type(name).__name__}]')

        # the name must be one that can be written to (and read back from) a
        # SHEPHARD file
        general_utilities.check_name_can_be_written(name, ProteinException, 'An attribute name')

        self._attributes[name] = val


    ## ------------------------------------------------------------------------
    ##
    def remove_attribute(self, name: str, safe: bool = True) -> None:
        """
        Function that removes a given attribute from the Protein based on the 
        passed attribute name. If the passed attribute does not exist or is not 
        associate with the Protein then this will trigger an exception 
        unless safe=False.

        Parameters
        ----------------

        name : str
            The parameter name that will be used to identify it

        safe : bool (default = True)
            Flag which if True with throw an exception if an 
            attribute this name does not exists. If set to
            False then if an attribute is not found it is simply
            ignored
            
        Returns
        ---------
        None
            No return type but will remove an attribute from the 
            protein if present.
            
        """

        if not general_utilities.is_hashable(name) or name not in self._attributes:
            if safe:
                raise ProteinException(f'Passed attribute [{name}] not found in {self}')
        else:
            del self._attributes[name]




    ###############################
    ##                           ##
    ##     TRACK FUNCTIONS       ##
    ##                           ##
    ###############################

    ## ------------------------------------------------------------------------
    ##
    @property
    def tracks(self) -> list[Track]:
        """
        Provides a list of Track objects associated with this
        protein
        
        Returns
        -------
        list
            returns a list of the Tracks (order will be consistent but is not 
            sorted).


        """
        return [self._tracks[k] for k in self._tracks]


    ## ------------------------------------------------------------------------
    ##
    @property
    def track_names(self) -> list[str]:
        """
        Provides a list of the keys associated with each track 
        associated with this protein.

        These keys can then be used to extract a specific track, or can be used
        to check if a Track is present.
        
        Returns
        -------
        list
            returns a list of the track keys associated with the protein. 


        """
        return list(self._tracks.keys())


    ## ------------------------------------------------------------------------
    ##
    @overload
    def track(self, name: str, safe: Literal[True] = ...) -> Track: ...

    @overload
    def track(self, name: str, safe: Literal[False]) -> Track | None: ...

    @overload
    def track(self, name: str, safe: bool) -> Track | None: ...

    def track(self, name: str, safe: bool = True) -> Track | None:

        """
        Function that returns a specific Track as defined by the name. 

        Recall that Tracks are defined by a name. If a Track by this name 
        exists this function returns the actual Track object, NOT the 
        **values** or **symbols** associated with the track. If a Track by 
        this name does *not* exist then if safe=True an exception will 
        be raised, otherwise the function returns None.
        
        For direct access to values and symbols, use the 
        ``<Protein>.get_track_values(<track_name>)`` and 
        ``<Protein>.get_track_symbols(<track_name>)``.

        Parameters
        ----------------
        name : str
            The track name. A list of valid names can be found using
            ``<Protein>.track_names`` (which returns a list of the valid
            track names).

        safe : bool (default = True)
            If True, requesting a Track that does not exist raises a 
            ProteinException; if False, None is returned instead.

        Returns
        ---------
        Unknown 
            Will either return the Track object associated with the name, OR
            will return None if safe=False and there was no Track object that
            matched the name.
        
        """

        if general_utilities.is_hashable(name) and name in self._tracks:
            return self._tracks[name]

        elif safe:
            raise exceptions.ProteinException(f'No track named [{name}] in protein {self.unique_ID}\n\nAvailable options are: {self.track_names!s}')

        # no Track by this name and safe=False (explicit return for mypy; this
        # is what the function already returned implicitly)
        return None



    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_track_values(self, name: str, start: int | None = ..., end: int | None = ..., safe: Literal[True] = ...) -> list[float]: ...

    @overload
    def get_track_values(self, name: str, start: int | None = ..., end: int | None = ..., *, safe: Literal[False]) -> list[float] | None: ...

    @overload
    def get_track_values(self, name: str, start: int | None = ..., end: int | None = ..., safe: bool = ...) -> list[float] | None: ...

    def get_track_values(self, name: str, start: int | None = None, end: int | None = None, safe: bool = True) -> list[float] | None:
        """
        Function that returns the values associated with a specific track, as 
        defined by the name.

        Recall that tracks are defined by a name. If a track by this name 
        exists this function returns the values IF these are associated 
        with the track. If no values are associated then the function will 
        throw an exception unless safe is set to False, in which case it 
        will return None.
        
        Parameters
        ----------------
        name : string
            The track name. A list of valid names can be found using
            ``<Protein>.track_names`` (which returns a list of the valid
            track names).

        start : int (default None)
            If provided defines the start position along the track. If not
            provided defaults to 1 (first residue in the protein).

        end : int (default None)
            If provided defines the end position along the track. If not
            provided defaults to the final residue in the protein.

        safe : bool (default = True)
            Flag which if true with throw an exception if a track that 
            matches the passed name does not already exist, or if the 
            Track is a symbols track (and so has no values).
            
        Returns
        ---------
        Unknown 
            Will either return the values associated with the track, OR
            will return None if safe=False and there was no values Track 
            that matched the name.
        
        """

        (_start, _end) = self.__build_start_end(start,end)
        
        # call internal function
        return self.__get_track_info(name, safe, _start, _end, 'values')



    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_track_symbols(self, name: str, start: int | None = ..., end: int | None = ..., safe: Literal[True] = ...) -> list[str]: ...

    @overload
    def get_track_symbols(self, name: str, start: int | None = ..., end: int | None = ..., *, safe: Literal[False]) -> list[str] | None: ...

    @overload
    def get_track_symbols(self, name: str, start: int | None = ..., end: int | None = ..., safe: bool = ...) -> list[str] | None: ...

    def get_track_symbols(self, name: str, start: int | None = None, end: int | None = None, safe: bool = True) -> list[str] | None:
        """
        Function that returns the symbols associated with a specific track,
        as defined by the name.
        
        Recall that tracks are defined by a name. If a track by this name 
        exists this function returns the symbols IF these are associated 
        with the track. If no symbols are associated then the function will 
        throw an exception unless safe is set to False, in which case it 
        will return None.

        Parameters
        ----------------
        name : string
            The track name. A list of valid names can be found using
            ``<Protein>.track_names`` (which returns a list of the valid
            track names).

        start : int (default = None)
            If provided defines the start position along the track. If not
            provided defaults to 1 (first residue in the protein).

        end : int (default = None)
            If provided defines the end position along the track. If not
            provided defaults to the final residue in the protein.

        safe : bool (default = True)
            Flag which if true with throw an exception if a track that 
            matches the passed name does not already exist, or if the 
            Track is a values track (and so has no symbols).
            
        Returns
        ---------
        Unknown 
            Will either return the symbols associated with the track, OR
            will return None if safe=False and there was no symbols Track 
            that matched the name.
        
        """

        # build the start and end position
        (_start, _end) = self.__build_start_end(start,end)

        # call internal function
        return self.__get_track_info(name, safe, _start, _end, 'symbols')



    ## ------------------------------------------------------------------------
    ##
    def __build_start_end(self, start: int | None, end: int | None) -> tuple[int, int]:
        """
        Internal function that sanity checks requested start end positions 
        and peforms type conversion
        
        Parameters
        -----------
        start : str or int or float or None:
            Start position, will be type converted to Int if not None

        end : str or int or float or None:
            End position, will be type converted to Int if not None

        Returns
        ----------
        tuple
           Returns a 2-position tuple where the first position is the 
           start position and the second the end position.

        """

        # set to default values OR validate and convert to int. Note that
        # _check_range_is_valid also checks both positions fall inside the
        # protein and that start <= end
        if start is None:
            start = 1

        if end is None:
            end = len(self)

        (_start, _end, _) = self._check_range_is_valid(start, end)

        return (_start, _end)

            

    ## ------------------------------------------------------------------------
    ##
    @overload
    def __get_track_info(self, name: str, safe: bool, start: int, end: int, mode: Literal['values']) -> list[float] | None: ...

    @overload
    def __get_track_info(self, name: str, safe: bool, start: int, end: int, mode: Literal['symbols']) -> list[str] | None: ...

    def __get_track_info(self, name: str, safe: bool, start: int, end: int, mode: Literal['values', 'symbols']) -> list[float] | list[str] | None:
        """
        Internal function that follows the exact same logic as the 
        public-facing get_track_symbols or get_track_values.
        

        Note that the start and end values passed here have already
        been validated.

        Parameters
        -----------
        name : str
            Track name

        safe : bool 
            Flag which if true with throw an exception if a track that 
            matches the passed name does not already exist.
                    
        start : int 
            Start position 

        end : int 
            End position

        Returns
        ----------
        None or list
            Returns either a list of values or symbols, or None if no
            Track with the passed name is present and safe is False.

        """
        
        t = self.track(name, safe)

        if t is None:
            # note - technically as the code is written now we don't need this, (the safety is dealt in get_track())
            # but I'm including it for best practice to avoid implicit dependencies in the code
            if safe:
                raise exceptions.ProteinException(f'No track named [{name}] in protein {self!s}\n\nAvailable options are: {self.track_names}')
            else:
                return None

        # check the track is the right type BEFORE we try and slice into it,
        # so safe=False returns None (as documented) rather than the Track
        # raising a TrackException
        if t.track_type != mode:
            if safe:
                raise exceptions.ProteinException(f'Requested track {mode} for track [{t.name}] in protein [{self}] but this is a {t.track_type} track, so no {mode} are available')
            else:
                return None

        # get values or symbols
        if mode == 'values':
            return t.values_region(start, end)
        else:
            return t.symbols_region(start, end)
        


    ## ------------------------------------------------------------------------
    ##
    def add_track(self, name: str, values: Iterable[float] | None = None, symbols: str | Iterable[str] | None = None, safe: bool = True, attributes: dict[str, Any] | None = None) -> None:
        """
        Function that adds a track to this protein. For more information 
        on Tracks see the relevant documentation. However, some general 
        guidelines are provided below for convenience.

        * A **values track** should be a list/array of numerical values

        * A **symbols track** should be a list or string of symbolic characters
        
        In either case, the iterable should have a 1:1 mapping with the sequence.
        Note that a Track must have EITHER values OR symbols - passing both
        raises an exception.

        Parameters
        ---------------
        name : string
            Name for track. NOTE that this is a unique identifier, 
            and each track within a given protein should must have a 
            unique name. 
            
        values : list or np.array (default None)
            A numerical iterable collection of values, where each value 
            maps to a specific residue in the sequence. 
            
        symbols : list or string (default None)
            A symbolic collection of characters, where each symbol maps 
            to a specific residue in the sequence. 
                   
        safe : bool (default = True)
            If set to True over-writing tracks will raise an exception,
            otherwise overwriting a track will simply over-write it.

        attributes : dict (default = None)
            Optional dictionary which allows an arbitrary set of attributes to
            be associated with the Track, in much the same way that they can be
            associated with a Protein. Note that Track attributes cannot
            currently be written to (or read from) SHEPHARD Tracks files.

        Returns
        ----------
        None
            Nothing, but adds a track to the calling object.

        """

        name = self.__validate_track_name(name)

        if name in self._tracks:
            if safe:
                raise exceptions.ProteinException(f'Trying to add Track [{name}] in protein [{self.name}] but Track already exists')

        self.__assign_track(name, lambda: Track(name, self, values, symbols, attributes))


    ## ------------------------------------------------------------------------
    ##
    def build_track_values_from_sequence(self, name: str, trackfunction: Callable[..., Iterable[float]], input_dictionary: dict[Any, Any] | None = None, safe: bool = True) -> None:
        """
        Tracks can be added as pre-loaded values. However, sometimes you 
        want to build a track based on some analysis of the sequence on 
        the fly. This function allows you to pass in your own function 
        (with keyword arguments in the keywords dictionary) that will take 
        in the protein sequence, generate a new track, and add that track 
        to the protein.
        
        build_track_values allows you to define a function that converts 
        amino acid sequence into a numerical list or np.array, which gets 
        written as a values track. If you want a symbols track, use 
        build_track_symbols_from_sequence().
        
        Specifically, the argument trackfunction must be a user-defined 
        function. This function can be defined anywhere, but should take 
        either one or two arguments:
        
        (1) The first/only argument should be an amino acid sequence.
        (2) The second argument a dictionary of key-value pairs.

        When build_track_values_from_sequence is called, the sequence of 
        the protein is passed as the first argument into the trackfunction, 
        and - if present - the input_dictionary is passed as the second 
        argument.
        
        In this way a new track is defined internally, with the track 
        function using the proteins sequence and any/all pass 
        input_dictionary to convert the sequence into some numerical 
        representation.

        Parameters
        ------------

        name : string
            Name of the track to be used. If a Track with this name already
            exists an exception is raised unless safe=False, in which case
            the existing Track is over-written.
            
        trackfunction : function
            A user define function that has the following properties:
        
            (1) First argument is expected to be amino acid sequence
            (2) Second argument (if provided) should be a dictionary which 
                is passed (untouched) THROUGH build_track_values 
                from sequence to the trackfunction at runtime

        input_dictionary : dictionary (default = None)
            This is a dictionary that will be passed to the trackfunction 
            as the second argument IF it is provided. In this way, the user 
            can pass an arbitrarily complex set of arguments to the 
            track function each time 
            
            the build_track_values_from_sequence is called.

        safe : bool (default = True)
            If set to True over-writing tracks will raise an exception, 
            otherwise overwriting a track will simply over-write it.
            
        Example
        ----------

        Below we offer an example for how one might defined a custom track-building function::

            # define a function that takes in a sequence and converts it 
            # into some other numerical list. Note this is INLINE with the 
            # code, or could be elsewhere. This function MUST take either 
            # ONE argument (sequence) or TWO arguments (sequence and 
            # input_dictionary). Also the names of these arguments does 
            # not matter, but the order does (i.e. first argument will 
            # always get the sequence).

            def trackbuilder(seq, input_dictionary):
                ''' 
                    This function takes in a sequence (seq) as first argument, 
                    and the v1 and v2 as additional arguments. See below for 
                    what it's doing (pretty simple).
                     
                '''
                newseq=[]  
                
                # we are extracting out the 'values' from the input dictionary
                # for the sake of code clarity
                v1 = input_dictionary['v1']
                v2 = input_dictionary['v2']
    
                # for each residue in the sequence
                for i in seq:
    
                    # is that residue in v1 (append 1) or v2 (append -1)? If 
                    # neither append 0
                    if i in v1:
                        newseq.append(1)
                    elif i in v2:
                        newseq.append(-1)
                    else:
                        newseq.append(0)
            
                return newseq
            
            # define the input_dictionary (note again that the variable names 
            # here do not matter)
            input_dictionary = {'v1':['K','R'], 'v2':['E','D']}  
    
            # now assuming ProtOb is a Protein object, this will add a new 
            # track
            ProtOb.build_track_values_from_sequence('charge_vector', trackbuilder, 
                                                    input_dictionary=input_dictionary)
 
        In this example we defined a function that converts an amino acid 
        string into a numerical list where positively charged residues = +1
        and negatively charged residues = -1. We applied this function to 
        generate a 'charge_vector' track.

        Note this is analagous to defining our function and then running::

            s = ProtOb.sequence
            newtrack = trackbuilder(s, input_dictionary)
            ProtOb.add_track('charge_vector', values=newtrack)


        **Some FAQs:**

        * Do I need to pass an input_dictionary to the custom function? No!
        * Does the name of the custom function matter? No!
        * Does the custom function have to accepted the amino acid sequence as the first argument? Yes!

        """

        name = self.__validate_track_name(name)

        if not callable(trackfunction):
            raise exceptions.ProteinException(f'trackfunction must be a function, but got an object of type [{type(trackfunction).__name__}]')

        # if this will overwrite an existing track and safe is on...
        if name in self._tracks:
            if safe:
                raise exceptions.ProteinException(f'Trying to add Track [{name}] in protein [{self.name}] but Track already exists')

        # build the new track with the trackfunction, correctly handling between 0 and n additional
        # arguments to be passed to the trackfunction
        if input_dictionary is None:
            built_track = trackfunction(self.sequence)
        else:
            built_track = trackfunction(self.sequence, input_dictionary)
            
        # finally add the track
        self.__assign_track(name, lambda: Track(name, self, values=built_track, symbols=None))



    ## ------------------------------------------------------------------------
    ##
    def build_track_symbols_from_sequence(self, name: str, trackfunction: Callable[..., str | Iterable[str]], input_dictionary: dict[Any, Any] | None = None, safe: bool = True) -> None:
        """
        Tracks can be added as pre-loaded values. However, sometimes you 
        want to build a track based on some analysis of the sequence on 
        the fly. This function allows you to pass in your own function 
        (with keyword arguments) that will take in the protein sequence, 
        generate a new track, and add that track to the Protein.

        build_track_symbols allows you to define a function that converts 
        amino acid sequence into a symbolic list or string, which gets 
        written as a symbols track. If you want a values track, use 
        build_track_values_from_sequence().
        
        Specifically, the argument trackfunction must be a user-defined 
        function. This function can be defined anywhere, but should take 
        either one or two arguments:        

        (1) The first/only argument should be an amino acid sequence.
        (2) The second argument a dictionary of key-value pairs.

        When build_track_symbols_from_sequence is called, the sequence of 
        the protein is passed as the first argument into the trackfunction, 
        and  - if present - the input_dictionary is passed as the second 
        argument.
        
        In this way a new track is defined internally, with the track 
        function using the proteins sequence and any/all pass 
        input_dictionary to convert the sequence into some other symbolic 
        representation.

        Parameters
        ------------

        name : string
            Name of the track to be used. If a Track with this name already
            exists an exception is raised unless safe=False, in which case
            the existing Track is over-written.

        trackfunction : funct
            A user define function that has the following properties:
        
            (1) First argument is expected to be amino acid sequence
            (2) Second argument (if provided) should be a dictionary which is 
                passed (untouched) THROUGH build_track_values from sequence to 
                the trackfunction at runtime

        input_dictionary : dict (default None)
            This is a dictionary that will be passed to the trackfunction as 
            the second argument IF it is provided. In this way, the user can 
            pass an arbitrarily complex set of arguments to the trackfunction 
            each time the build_track_symbols_from_sequence is called.            

        safe : bool (default = True)
            If set to True over-writing tracks will raise an exception, 
            otherwise overwriting a track will simply over-write it.

        Example
        --------        
        
        Below we offer an example for how one might defined a custom track-building function::

            # define a function that takes in a sequence and converts it into some 
            # other symbolic representation as a string. Note this is INLINE with 
            # the code, or could be elsewhere. This function MUST take either ONE 
            # argument (sequence) or TWO arguments (sequence and input_dictionary).
            # 
            # Also the names of these arguments does not matter, but the order does 
            # (i.e. first argument will always get the sequence).

            def trackbuilder(seq, input_dictionary):
                ''' 
                    This function takes in a sequence (seq) as first argument, 
                    and the v1 and v2 as additional arguments. See below for what 
                    it's doing (pretty simple).                
                '''
                new_string_list=[]  
                
                # we are extracting out the 'values' from the input dictionary
                # for the sake of code clarity
                v1 = input_dictionary['v1']
                v2 = input_dictionary['v2']

                # for each residue in the sequence
                for i in seq:
    
                    # is that residue in v1 (append 1) or v2 (append -1)? If neither 
                    # append 0
                    if i in v1:
                        new_string_list.append('+')
                    elif i in v2:
                        new_string_list.append('-')
                    else:
                        new_string_list.append('0')
            
                # convert the list into a string
                newstring = "".join(new_string_list)
                return newstring
            
            # define the input_dictionary (note again that the variable names  
            # here do not matter)
            input_dictionary = {'v1':['K','R'], 'v2':['E','D']}

            # now assuming ProtOb is a Protein object, this will add a new track
            ProtOb.build_track_symbols_from_sequence('charge_string', trackbuilder, 
                                                     input_dictionary=input_dictionary)
        
        In this example we defined a function that converts an amino acid 
        string into a coarse-grained string representation where positive 
        residues are "+", negative are "-" and neutral are "0".
        
        Note this is analagous to defining our function and then running::

            s = ProtOb.sequence
            newtrack = trackbuilder(s, input_dictionary)
            ProtOb.add_track('charge_string', symbols=newtrack)

        **FAQs:**

        * Do I need to pass an input_dictionary to the custom function? No        
        * Does the name of the custom function matter? No!
        * Does the custom function have to accepted the amino acid sequence as the first argument? Yes!

        """

        name = self.__validate_track_name(name)

        if not callable(trackfunction):
            raise exceptions.ProteinException(f'trackfunction must be a function, but got an object of type [{type(trackfunction).__name__}]')

        # if this will overwrite an existing track and safe is on...
        if name in self._tracks:
            if safe:
                raise exceptions.ProteinException(f'Trying to add Track [{name}] in protein [{self.name}] but Track already exists')

        # build the new track with the trackfunction, correctly handling between 0 and n additional
        # arguments to be passed to the trackfunction
        if input_dictionary is None:
            built_track = trackfunction(self.sequence)
        else:
            built_track = trackfunction(self.sequence, input_dictionary)
            
        # finally add the track
        self.__assign_track(name, lambda: Track(name, self, values=None, symbols=built_track))



    ## ------------------------------------------------------------------------
    ##
    def build_track(self, name: str, input_data: Any, track_definition_function: Callable[[Any], dict[str, Any]], safe: bool = True) -> None:
        """
        Function that constructs a track using a given 
        track_definition_function and a user provided input_data object. Very 
        little constraint is set here, other than the fact the name should be a 
        string and the track_definition function should return a dictionary 
        with EITHER a `values` OR a `symbols` key, where the corresponding 
        value is bona-fide track input data (a Track cannot have both).
        
        Parameters
        ------------

        name : string
            Name of the track to be used. If a Track with this name already
            exists an exception is raised unless safe=False, in which case
            the existing Track is over-written.
            
        input_data : ?
            Some kind of data that will be passed to the track_definition_function 
        
        track_definition_function : function
            Function that takes in `input_data` and returns a dictionary 
            with either a 'values' or a 'symbols' key (a missing key is 
            treated as None). The corresponding data will be added as a 
            new track defined by name.

        safe : bool (default = True)
            If set to True over-writing tracks will raise an exception, 
            otherwise overwriting a track will simply over-write it.

        Returns
        ------------
        None
            No return type, but a new track is added to the Protein.

        """

        name = self.__validate_track_name(name)

        if name in self._tracks:
            if safe:
                raise exceptions.ProteinException(f'Trying to add Track [{name}] in protein [{self.name}] but Track already exists')

        if not callable(track_definition_function):
            raise exceptions.ProteinException(f'track_definition_function must be a function, but got an object of type [{type(track_definition_function).__name__}]')

        track_out = track_definition_function(input_data)

        if not isinstance(track_out, dict):
            raise exceptions.ProteinException(f'track_definition_function must return a dictionary with a "values" or "symbols" key, but returned an object of type [{type(track_out).__name__}]')

        values = track_out.get('values', None)
        symbols = track_out.get('symbols', None)

        self.__assign_track(name, lambda: Track(name, self, values=values, symbols=symbols))



    ## ------------------------------------------------------------------------
    ##
    def __validate_track_name(self, name: str) -> str:
        """
        INTERNAL FUNCTION (not for public API use)

        Checks a Track name is usable and returns it as a string. Track 
        names are written to (and read back from) Tracks files as strings, 
        so a name that is not a string does not survive being saved, and a
        missing or empty name cannot be read back at all.

        Parameters
        ---------------
        name : unknown
            The name passed for the new Track.

        Returns
        ---------------
        str
            The Track name.

        Raises
        ---------------
        shephard.exceptions.ProteinException
            If the name is None or an empty (or whitespace-only) string.

        """

        if name is None or len(str(name).strip()) == 0:
            raise exceptions.ProteinException(f'A Track name cannot be None or an empty string (in {self})')

        return str(name)


    ## ------------------------------------------------------------------------
    ##
    def __assign_track(self, name: str, build_track: Callable[[], Track]) -> None:
        """
        INTERNAL FUNCTION (not for public API use)

        Function that assigns an already-constructed Track to this Protein,
        taking care of the case where an existing Track of the same name is
        being over-written.

        This matters because the Proteome keeps a count of how many Tracks
        carry each name (which is what unique_track_names reports). Simply
        writing over the entry in self._tracks leaves the replaced Track
        counted forever, so a Track name could linger in the Proteome after
        every Track with that name had been removed.

        The new Track is built by calling build_track() AFTER the old Track
        has been removed. This matters because a Track name is tied to a 
        single track type (values or symbols) across the Proteome; if the 
        old Track were still counted, replacing (say) the only values Track 
        called 'x' with a symbols Track called 'x' would be rejected. If 
        building the new Track fails, the old Track is restored, so a failed
        overwrite leaves the pre-existing Track (and the Proteome's 
        book-keeping) exactly as it was.

        Parameters
        ---------------
        name : str
            Name the Track will be stored under.

        build_track : callable
            Function taking no arguments that constructs and returns the new
            Track object.

        Returns
        ---------------
        None
            No return type, but assigns the Track to the Protein.

        """

        old_track = self._tracks.get(name, None)

        if old_track is not None:
            self.remove_track(old_track)

        try:
            new_track = build_track()
        except Exception:

            # put the old Track back (including its book-keeping entry)
            if old_track is not None:
                self._tracks[name] = old_track
                self.proteome._Track__update_track_names(name, old_track.track_type)
            raise

        self._tracks[name] = new_track



    ## ------------------------------------------------------------------------
    ##        
    def remove_track(self, track_object: Track | None, safe: bool = True) -> None:
        """
        Function that removes a given Track from the Protein based on the 
        passed Track object. If the passed Track does not exist or is not 
        associate with the protein then this will trigger an exception 
        unless safe=False.

        Parameters
        ------------
        track_object : shephard.track.Track Object or None
            Track Object that will be used to retrieve a given protein.
            Note that remove_track() can tollerate None as the object if 
            Safe=False to enable a single for-loop to iterate over a 
            proteome and remove all tracks of a specific type without 
            worrying as to if the track is present or not.

        safe : bool (default = True)
            Flag that if set to True means if a passed track is missing 
            from the underlying protein object an exception wll be raised 
            (ProteinException). If False a missing track is ignored.

        Returns
        -----------
        None
            No return type but will remove track from the protein
           
        """

        # this means we can pass a None into the remove tracks function and it doesnt kill things - makes
        # it syntactically simple to search over a proteome to remove tracks of a specific type using
        if not isinstance(track_object, Track):
            if not safe:
                return 
            else:
                raise ProteinException('track_object was not a Track, but safe=True')
                
        # note we check this EXACT Track object is held by this Protein (rather
        # than just matching the name) so a same-named Track from another 
        # Protein, or a stale Track that has since been over-written, cannot 
        # delete this Protein's current Track
        if self._tracks.get(track_object.name, None) is track_object:
            # name-mangled hook: inside class Protein this resolves to
            # Proteome._Protein__decrement_track_names, which mypy cannot see
            self.proteome.__decrement_track_names(track_object.name)  # type: ignore[attr-defined]
            del self._tracks[track_object.name]
        else:
            if safe:
                raise ProteinException(f'Passed Track [{track_object}] not found in {self}')



    ###############################
    ##                           ##
    ##     DOMAIN FUNCTIONS      ##
    ##                           ##
    ###############################

    ## ------------------------------------------------------------------------
    ##
    @property
    def domains(self) -> list[Domain]:
        """
        Returns a list of the Domain objects associated with this protein,
        sorted by first reside of the domain.
        """
    
        domain_list = [self._domains[k] for k in self._domains]
        domain_list.sort(key=lambda x: x.start, reverse=False)

        return domain_list


    ## ------------------------------------------------------------------------
    ##
    @property
    def domain_names(self) -> list[str]:
        """
        Returns a list of the domain names associated with this protein
        """
        
        domain_list = self.domains
                
        return [d.domain_name for d in domain_list]


    ## ------------------------------------------------------------------------
    ##
    @property
    def domain_types(self) -> list[str]:
        """
        Returns a list of the unique domain types associated with this protein. 
        There will be no duplicates here.
        
        """

        # define an empty set
        domain_types = set([])

        # cycle through the domains and add the domain type to the set
        for domain in self._domains:
            domain_types.add(self._domains[domain].domain_type)

        # convert the set to a list and return
        return list(domain_types)



    ## ------------------------------------------------------------------------
    ##
    @overload
    def domain(self, name: str, safe: Literal[True] = ...) -> Domain: ...

    @overload
    def domain(self, name: str, safe: Literal[False]) -> Domain | None: ...

    @overload
    def domain(self, name: str, safe: bool) -> Domain | None: ...

    def domain(self, name: str, safe: bool = True) -> Domain | None:

        """
        Function that returns a specific domain as defined by the name. 
        Note it is often more useful to request a domain by type rather 
        than by the name, in which case get_domains_by_type(<domain_type>) 
        is the relevant syntax. Note domains can also be requested based 
        on position (get_domains_by_position).

        Parameters
        ----------------
        name : string
            The Domain name. A list of valid names can be found using
            ``<Protein>.domain_names`` (which returns a list of the valid
            domain names).
             
        safe : bool (default = True)
            Flag which if true with throw an exception if no domain exists 
            with this name. If false function will return None instead.

        Returns
        ---------
        Unknown 
            Will either return the Domain object associated with the name, 
            OR will return None if safe=False and there was no Domain object 
            that matched the name.
        """

        if general_utilities.is_hashable(name) and name in self._domains:
            return self._domains[name]
        elif safe:
            raise exceptions.ProteinException(f'No domains named [{name}] in protein {self.unique_ID}\n\nAvailable domains are: {self.domain_names!s}')

        # no Domain by this name and safe=False (explicit return for mypy;
        # this is what the function already returned implicitly)
        return None

      
    ## ------------------------------------------------------------------------
    ##
    def add_domains(self, list_of_domains: list[dict[str, Any]], safe: bool = True, autoname: bool = False, verbose: bool = False) -> None:
        """
        Function that takes a list of domain dictionaries and adds those 
        domains to the protein.

        Each domain dictionary within the list must have a key-value pair 
        that defines the following info:
                    
        * **start** - domain start position (in real sequence, not i0 indexing)
        * **end** - domain end position (in real sequence, not i0 indexing)
        * **domain_type** - type of the domain (string)
        * **attributes** - a dictionary of attributes to associated with the domain (optional)
        
        Note that in start, end, and domain_type are the only required 
        key-value pairs required in the dictionary.
        
        If you wish to add many domains to main proteins, see 
        interfaces.si_domains.add_domains_from_dictionary()

        Parameters
        -------------

        list_of_domains : list 
            A list of domain dictionaries. A "domain dictionary" is defined above, 
            but in short is a dictionary with the following key-value pairs:

            * REQUIRED:
               * start - int (domain start position)
               * end - int (domain end position)
               * domain_type - string (domain type)

            * OPTIONAL:
               * attributes - dictionary of arbitrary key-value pairs that will be associated with the domain

        safe : bool (default = True)
            If set to True over-writing domains will raise an exception. 
            If False, overwriting a domain will silently over-write. 
            
        autoname : bool (default = False)
            If autoname is set to true, this function ensures each domain 
            ALWAYS has a unique name - i.e. the allows for multiple domains 
            to be perfectly overlapping in position and type. This is 
            generally not going to be required and/or make sense, but having
            this feature in place is useful. In general we want to avoid this 
            as it makes it easy to include duplicates which by default are 
            prevented when autoname=False.

        verbose : bool (default = False)
            Flag that defines how 'loud' output is. If True, a warning is
            printed for any domain that is skipped because it could not be
            added (only relevant when safe=False).

        Returns
        -------
        None
            No return value, but will add the passed domains to the protein or 
            throw an exception if something goes wrong!
        
        """

        # validate the list of domains up front, so malformed input fails 
        # before anything is added. Note we pass a dictionary keyed by this 
        # protein's unique_ID so we can reuse the same checks as the 
        # interfaces use
        check_annotation_dictionary({self.unique_ID: list_of_domains}, ['start', 'end', 'domain_type'], 'Protein.add_domains()')

        # note we add the domains directly to this Protein, rather than 
        # looking the Protein up in the Proteome by unique_ID (which would 
        # silently do nothing, or annotate a different Protein, if this 
        # Protein has been removed from or replaced in its Proteome)
        domain_names_before = set(self._domains)

        for domain in list_of_domains:
            try:
                self.add_domain(domain['start'], domain['end'], domain['domain_type'], attributes=domain.get('attributes', None), safe=safe, autoname=autoname)
            except (ProteinException, exceptions.DomainException) as e:

                if safe:

                    # remove the domains this call has already added, so a 
                    # bad domain part-way through the list does not leave the
                    # Protein with only some of them (which would also mean 
                    # re-running with the list fixed fails, because the 
                    # earlier domains already exist). With safe=True no 
                    # existing domain can have been over-written, so every 
                    # domain that was not there before was added by this call
                    for domain_name in list(self._domains):
                        if domain_name not in domain_names_before:
                            self.remove_domain(self._domains[domain_name])

                    msg = f"- unable to add domain at {domain['start']}-{domain['end']} on {self} (no domains were added)"
                    exceptions.print_and_raise_error(msg, e)

                elif verbose:
                    msg = f"- skipping domain at {domain['start']}-{domain['end']} on {self}"
                    exceptions.print_warning(f'{msg}: {e}')


        
    ## ------------------------------------------------------------------------
    ##
    def add_domain(self, start: int, end: int, domain_type: str, attributes: dict[str, Any] | None = None, safe: bool = True, autoname: bool = False) -> None:
        """
        Function that adds a domain to the protein. Each domain is given a 
        name of the form <domain_type>_<start>_<end>, which must be unique 
        within the protein (see autoname). Domain type can be used to assign 
        a specific type if we want to retrieve domains of a specific type at 
        some point. Position indexing is done for 1 - i.e. the first residue 
        in a protein is 1, not 0.

        Parameters
        -----------

        start : int
            Position of the start of the domain, inclusive.

        end : int 
            Position of the end of the domain, inclusive. i.e. if we had 
            a domain that ran from start=10 end=20, it would be 11 residues 
            long and include residues [10, 11, 12, ..., 19, 20].

        domain_type : str 
            Non-unique string that allows a type identifier to be associated 
            with a domain. Cannot be None or an empty string.

        attributes : dict (default = None)
            Optional dictionary which allows an arbitrary set of attributes to 
            be associated with a domain, in much the same way that they can be 
            associated with a protein. 

        safe : bool (default = True)
            If set to True over-writing an existing domain (i.e. one with the 
            same type, start and end) will raise an exception, otherwise the 
            existing domain will simply be over-written. 

        autoname : bool (default = False)
            If autoname is set to true, this function ensures each domain 
            ALWAYS has a unique name - i.e. the allows for multiple domains 
            to be perfectly overlapping in position and type. This is generally 
            not going to be required and/or make sense, but having this feature 
            in place is useful. In general we want to avoid this as it makes it 
            easy to include duplicates which by default are prevented when 
            autoname=False.
        """

        # validate and cast input data. Note cast_position raises a 
        # ProteinException for things like 'abc', None or 2.5, rather than 
        # letting a raw ValueError/TypeError escape (or silently truncating)
        start = general_utilities.cast_position(start, ProteinException, name='Domain start')
        end = general_utilities.cast_position(end, ProteinException, name='Domain end')

        if domain_type is None or len(str(domain_type).strip()) == 0:
            raise ProteinException(f'domain_type cannot be None or an empty string (domain at {start}-{end} in {self})')

        domain_type = str(domain_type)

        # append start and end position to name. 
        full_name = f"{domain_type}_{int(start)}_{int(end)}"    
        
        # if this domain name was already found... (note we test against the
        # _domains dict, which is keyed by full_name, so this is an O(1)
        # lookup rather than rebuilding/sorting the domain list every call)
        if full_name in self._domains:

            # the name being taken does not mean this exact domain already 
            # exists: a different domain can hold the name, either because 
            # it was renamed with Domain.update_domain_name() or because an
            # autonamed <type>_<start>_<end>_<n> happens to match (e.g. the
            # second 'TM' domain at 1-1 is called TM_1_1_1, which is also the
            # default name for a 'TM_1' domain at 1-1). In that case there is
            # nothing to over-write (or to protect with safe), and the new 
            # domain just needs a name of its own
            existing_domain = self._domains[full_name]
            is_same_domain = (existing_domain.domain_type == domain_type and existing_domain.start == start and existing_domain.end == end)

            # if we're in autoname mode create a new unique name. This acts to add an incrementer to the
            # end and cycles through until a unique domaintype_star_end_incrementer name is found, where 
            # incremementer keeps being incremented
            if autoname or not is_same_domain:
                increment = 0
                found = False

                while not found:

                    increment = increment + 1
                    newname = f"{domain_type}_{int(start)}_{int(end)}_{int(increment)}"

                    if newname not in self._domains:
                        found = True
                full_name = newname
            elif safe:
                raise exceptions.ProteinException(f'Domain [{full_name}] already found in proteins {self.name}')

        new_domain = Domain(start, end, self, domain_type, full_name, attributes=attributes)

        # if we are over-writing an existing Domain, remove the old one properly
        # rather than just writing over it - remove_domain() also decrements the
        # Proteome's domain-type book-keeping, which would otherwise keep
        # counting the Domain we just discarded. Note we only do this once the
        # new Domain has been built, so a failed construction leaves the
        # pre-existing Domain untouched
        if full_name in self._domains:
            self.remove_domain(self._domains[full_name])

        self._domains[full_name] = new_domain



    ## ------------------------------------------------------------------------
    ##
    def build_domain(self, input_data: Any, domain_definition_function: Callable[[Any], list[dict[str, Any]]], safe: bool = True, autoname: bool = False) -> None:
        """
        Function that is somewhat analogous to build_tracks, but allows the
        user to define a custom function (domain_definition_function) that 
        takes input_data and returns domain information, and then assigns        
        that domain information to a new domain


        Parameters
        ----------
        input_data : anything
            Any input that makes sense when passed to the 
            domain_definition_function().

        domain_definition_function : function
            A function that takes a single argument (input_data) and returns
            a list of zero or more domain dictionaries. Each dictionary within
            the list defines the following info ::

                start       : domain start position
                end         : domain end position
                domain_type : type of the domain
                attributes  : a dictionary of attributes to associate with
                              the domain (optional)

            Note that start, end, and domain_type are required, while 
            attributes are optional. Note also that the 
            domain_definition_function MUST return a list of zero or more 
            dictionaries.

        safe : bool (default = True)
            Flag which if true with throw an exception of a domain with the 
            same name already exists.

        autoname : bool
            If autoname is set to True, this function ensures each domain 
            ALWAYS has a unique name - i.e. the allows for multiple domains 
            to be perfectly overlapping in position and type. This is generally 
            not going to be required and/or make sense, but having this feature
            in place is useful. In general we want to avoid this as it makes it 
            easy to include duplicates which by default are prevented when 
            autoname=False.
        """

        # build our domain definitions. Should probably add code that ensyres
        # domain_definitions is a list
        if not callable(domain_definition_function):
            raise exceptions.ProteinException(f'domain_definition_function must be a function, but got an object of type [{type(domain_definition_function).__name__}]')

        domain_definitions = domain_definition_function(input_data)

        # note we pass safe and autoname through - previously these were
        # accepted, documented, and then silently dropped
        self.add_domains(domain_definitions, safe=safe, autoname=autoname)

    ## ------------------------------------------------------------------------
    ##        
    def remove_domain(self, domain_object: Domain | None, safe: bool = True) -> None:
        """
        Function that removes a given domain from the protein based on the 
        passed domain object. If the passed domain does not exist or is not 
        associate with the protein then this will trigger an exception unless 
        safe=False.

        Parameters
        ------------
        domain_object : Domain Object
            Domain Object that will be removed from the protein

        safe : bool (default = True)
            If True (default), passing something that is not a Domain, or a 
            Domain that is not in this protein, raises a ProteinException.
            If False, such input is silently ignored.

        Returns
        -----------
        None
            No return type but will remove a domain from the protein if 
            present.
           
        """
        if not isinstance(domain_object, Domain):
            if not safe:
                return 
            else:
                raise ProteinException(f'{domain_object} was not a Domain, but safe=True.')

        # note we check this EXACT Domain object is held by this Protein (rather
        # than just matching the name) so a same-named Domain from another 
        # Protein, or a stale Domain that has since been over-written, cannot
        # delete this Protein's current Domain
        if self._domains.get(domain_object.domain_name, None) is domain_object:
            
            # update proteome (name-mangled hook: inside class Protein this
            # resolves to Proteome._Protein__decrement_domain_types, which
            # mypy cannot see)
            self.proteome.__decrement_domain_types(domain_object.domain_type)  # type: ignore[attr-defined]

            # remove object
            del self._domains[domain_object.domain_name]

        else:
            if safe:
                raise ProteinException(f'Passed Domain [{domain_object}] not found in {self}')
            


    ## ------------------------------------------------------------------------
    ##
    def get_domains_by_position(self, position: int, wiggle: int = 0) -> list[Domain]:
        """
        Functions that allows all domains found at a position to be returned.

        Wiggle defines +/- residues that are allowed (default = 0) in the search
        operation.

        Parameters
        ----------------
        
        position : int
            Residue position of interest (position in sequence).

        wiggle : int (default = 0)
            Value +/- the position (i.e. lets you look at sites around a 
            specific position).

        Returns
        --------------
        list
            Returns a list of Domain objects in the order they appear
            in the protein.

        """

        return self.get_domains_by_range(position, position, wiggle=wiggle, mode='overlap')



    ## ------------------------------------------------------------------------
    ##
    def get_domains_by_position_and_type(self, position: int, domain_type: str, wiggle: int = 0) -> list[Domain]:
        """
        Functions that allows all domains found at a position and of a specific
        type to be returned.

        Wiggle defines +/- residues that are allowed (default = 0) in the search
        operation.

        Parameters
        ----------------
        
        position : int
            Residue position of interest (position in sequence).

        domain_type : str
            String used to match the against the domain types

        wiggle : int (default = 0)
            Value +/- the position (i.e. lets you look at sites around a 
            specific position).

        Returns
        --------------
        list
            Returns a list of Domain objects in the order they appear
            in the protein.

        """

        # get all domains at the position
        local_domains =  self.get_domains_by_range(position, position, wiggle=wiggle, mode='overlap')


        return_domains = []
        for d in local_domains:
            if d.domain_type == domain_type:
                return_domains.append(d)

        return return_domains



    ## ------------------------------------------------------------------------
    ##
    def get_domains_by_range(self, start: int, end: int, wiggle: int = 0, mode: Literal['internal', 'overlap-strict', 'overlap'] = 'overlap-strict') -> list[Domain]:

        """
        Function that allows all domains in a protein that are found within
        a given range to be returned. Three possible modes can be used here;
        'internal', 'overlap-strict' and 'overlap' (default = 
        'overlap-strict').
        
        'internal' means that the range defined by start and end is 100% 
        within the domains identified. For example, if a domain was 
        between positions 50 and 100 then a range of 60 to 80 would 
        identify that domain but a range of (say) 40 to 120 would not.
        This is the least permissive mode.

        'overlap-strict' means that the range defined by start and end
        overlaps with the entire domain, but extra residues on at 
        the start and the end of domain are not penalized. For example,
        if a domain was between positions 50 and 100 then a range 
        of 40 to 120 would be identified because the domain fully 
        overlaps. However a range of 40 to 70 would not. This is the
        second least permissive mmode, and all domains defined by 
        'internal' are also identified by overlap-strict.

        'overlap' means that the range can also straddle domain boundaires.
        for example if a domain was between position 50 and 100 and the
        range was between 40 and 70 this would count - essentially this
        means any domains that overlap with the passed range in any
        way are included. This is the most permissive mode, and all domains
        identified by 'internal' and 'overlap-strict' are also identified
        by 'overlap'.

        Parameters
        ---------------
        start : int
            Start of region of interest (position in sequence)

        end : int
            End of region of interest (position in sequence)

        wiggle : int (default = 0)
            Value +/- at the edges that are included. 

        mode : str (default = 'overlap-strict')
            Selector that allows the mode to be used for domain overlap
            to be defined. Must be one of 'internal', 'overlap-strict',
            or 'overlap'. Definitions and meaning described above.
        
        Returns
        --------------
        list
            Returns a list of Domain objects in the order they appear
            in the protein.

        """

        # check the mode keyword is valid
        general_utilities.valid_keyword('mode', mode, ['internal','overlap-strict','overlap'])

        # check the start, end, and wiggle values are valid (and cast to int)
        (start, end, wiggle) = self._check_range_is_valid(start, end, wiggle)

        return_list = []
        
        p1 = max(1, start - wiggle)
        p2 = min(end + wiggle, self._len)

        # cycle through each domain in the protein and build a list of those domains defined by the range
        for domain in self.domains:

            valid = False

            # this scenario always means overlap
            if p1 >= domain.start and p2 <= domain.end:
                valid = True

            # if we're using overlap strict or overlap then have a second criterion
            if valid is False and (mode == 'overlap-strict' or mode == 'overlap'):
                if p1 <= domain.start and p2 >= domain.end:
                    valid = True

            # if we haven't already found an domain and the mode is overlap
            # then ANY shared residue counts. Note positions are inclusive, 
            # so a range ending on the domain's first residue overlaps it 
            # (previously this used p2 > domain.start, which missed that case)
            if valid is False and mode == 'overlap':

                if p1 <= domain.end and p2 >= domain.start:
                    valid = True
            

            if valid is True:
                return_list.append(domain)

        return return_list


    ## ------------------------------------------------------------------------
    ##
    def get_domains_by_type(self, domain_type: str, perfect_match: bool = True) -> list[Domain]:
        """
        Function that returns a list of domains as matched against
        a specific domain type name.
        
        Parameters
        ------------
        domain_type : string
            String associated domain_type that you want to search for.

        perfect_match : bool (default = True)
            Flag that identifies if the domain names should be a perfect 
            match (=True) or if the string passed should just appear 
            somewhere in the domain_type .
            
        Returns
        -----------
        list
            Returns a list of Domain objects that match the requested type. 
            Objects are ordered by starting position in sequence.
                                
        """

        # t.find() below needs a string
        if not perfect_match and not isinstance(domain_type, str):
            raise ProteinException(f'domain_type must be a string when perfect_match=False, but got an object of type [{type(domain_type).__name__}]')

        if perfect_match:
            def selection(t: str) -> bool:
                if t  == domain_type:
                    return True
                else:
                    return False
        else:
            def selection(t: str) -> bool:
                if t.find(domain_type) > -1:
                    return True
                else:
                    return False

        domain_list = []
        for d in self.domains:
            if selection(d.domain_type):
                domain_list.append(d)

        domain_list.sort(key=lambda x: x.start, reverse=False)


        return domain_list
            
        

    ###############################
    ##                           ##
    ##     SITE FUNCTIONS        ##
    ##                           ##
    ###############################


    ## ------------------------------------------------------------------------
    ##
    @property
    def sites(self) -> list[Site]:
        """
        Provides a list of the sites associated with
        every site on the protein. Sorted N to C terminal.
        """

        # note we walk the positions in sorted order rather than in the order
        # sites happened to be added, so the returned list really is sorted
        # N to C terminal, as documented. Sites that share a position are
        # returned in the order they were added
        all_sites = []
        for k in self.site_positions:
            for s in self._sites[k]:
                all_sites.append(s)

        return all_sites


    ## ------------------------------------------------------------------------
    ##
    @property
    def site_positions(self) -> list[int]:
        """
         Provides a list of the sorted positions where 
        a site is found the protein. Sorted N to C terminal.
        """

        site_keys = list(self._sites.keys())
        site_keys.sort()
        return site_keys


    ## ------------------------------------------------------------------------
    ##
    @property
    def site_types(self) -> list[str]:
        """
        Returns a list of the unique site types associated 
        with this protein. There will be no duplicates here.        
        """

        # define an empty set
        site_types = set([])

        # cycle through the domains and add the domain type to the set
        for position in self._sites:
            site_types.update(set(site.site_type for site in self._sites[position]))

        # convert the set to a list and return
        return list(site_types)


    ## ------------------------------------------------------------------------
    ##
    def site(self, position: int, safe: bool = True) -> list[Site]:
        """
        Returns the list of sites that are found at a given position. 
        Note that - in general site() should be used to retrieve sites 
        you know exist while `get_sites_by_position()` offers a way to more 
        safely get sites at a position. Site will throw an exception 
        if the position passed does not exist (while `get_sites_by_position()` 
        will not).

        Parameters
        -------------
        position : int
            Defines the position in the sequence we want to interrogate 

        safe : bool (default = True)
            If True, requesting a position with no sites raises a 
            ProteinException; if False an empty list is returned instead.

        Returns
        ---------
        list
            Returns a list with between 0 and n sites. Will raise an exception
            if the passed position cannot be found in the codebase unless safe=False,
            in which case an empty list is returned. Note the list is a copy,
            so it is safe to (for example) remove Sites while iterating over it.

        """

        position = general_utilities.cast_position(position, ProteinException)

        # note we return a copy of the list - returning the internal list 
        # meant that iterating over it while calling remove_site() skipped 
        # every other Site, and mutating it corrupted the book-keeping
        if position in self._sites:
            return list(self._sites[position])

        if safe:
            raise exceptions.ProteinException(f'No sites at position {position} in protein {self.unique_ID}\n\nAvailable sites are: {self.site_positions!s}')
        else:
            return []
            


    ## ------------------------------------------------------------------------
    ##
    def add_site(self, position: int, site_type: str, symbol: str | None = None, value: float | None = None, attributes: dict[str, Any] | None = None) -> None:
        """
        Function that adds a site to a specific position in the sequence. 
        Sites are indexed by residue position, and multiple sites can 
        co-exist  on the same site, so no name is required (unlike Proteins, 
        Tracks or Domains).
       
        site_type is a non-unique identifier that allows sites to be 
        specifically identified/selected.

        Sites can be associated with a numerical value, a symbol, or both. 
        Sites can also have attributes associated with them.        

        If you wish to add many sites to many proteins, see:
        
            interfaces.si_sites.add_sites_from_dictionary()
        
        Parameters
        -----------

        position : int
            Position of site (recall we index from 1 - i.e. the first 
            residue in  a protein = 1, not 0. Note that this value is cast 
            to int, but a non-integer value (e.g. 2.5) raises an exception.

        site_type : string 
            Non-unique string that allows a type identifier to be associated 
            with a site.

        symbol : string (default = None)
            Symbol associated with a site. Symbols are string-based - will 
            often be a single character but could be multiple characters. 

        value : float64 (default = None)
            Numerical value associated with a site. Note that the value is 
            cast to a float64. 

        attributes : dict (default = None)
            Optional dictionary which allows an arbitrary set of attributes 
            to be associated with a domain, in much the same way that they 
            can be associated with a protein. 
        
        """
        
        # validates (and casts to int) the position
        position = self._check_position_is_valid(position, helper_string=f"Trying to add site to protein [{self!s}] at position [{position}] - this falls outside the protein's dimensions [1-{self._len}]")

        if site_type is None or len(str(site_type).strip()) == 0:
            raise ProteinException(f'site_type cannot be None or an empty string (site at {position} in {self})')

        # build the Site BEFORE touching self._sites, so if construction fails
        # (e.g. a value that cannot be cast to a float) we do not leave an 
        # empty entry behind at this position
        new_site = Site(position, site_type, self, symbol, value, attributes)

        # add the site!
        self._sites.setdefault(position, []).append(new_site)


    ## ------------------------------------------------------------------------
    ##        
    def remove_site(self, site_object: Site | None, safe: bool = True) -> None:
        """
        Function that removes a given site from the protein based on the
        passed site object. If the passed site does not exist or is not 
        associate with the protein then this will trigger an exception 
        unless safe=False.

        Parameters
        ------------
        site_object : Site Object
            Site object that will be removed from the protein. Note 
            that remove_site() can tollerate None as the site_object if 
            Safe=False to enable a single for-loop to iterate over a 
            proteome and remove all sites of a specific type without 
            worrying as to if the site is present or not.

        safe : bool
            Flag that if set to True means if the passed Site is not in 
            this protein an exception wll be raised (ProteinException). 
            If False a missing Site is ignored.

        Returns
        -----------
        None
            No return type but will remove site from the protein
           
        """

        if not isinstance(site_object, Site):
            if not safe:
                return 
            else:
                raise ProteinException('site_object was not a Site, but safe=True.')


        # excise the site positions
        site_position = site_object.position

        if site_position not in self._sites:
            if not safe:
                return
            else:
                raise ProteinException(f'Site object is at position {site_position} but no sites were found in protein {self.unique_ID} at this position')
            

        # if the passed object is found at the excised position. Note we match
        # on identity rather than equality
        idx = next((i for i, s in enumerate(self._sites[site_position]) if s is site_object), None)
        if idx is not None:

            # name-mangled hook: inside class Protein this resolves to
            # Proteome._Protein__decrement_site_types, which mypy cannot see
            self.proteome.__decrement_site_types(site_object.site_type)  # type: ignore[attr-defined]

            # remove object
            del self._sites[site_position][idx]

            # remove position entry if no other sites at that location 
            if len(self._sites[site_position]) == 0:
                del self._sites[site_position]
        else:
            if safe:
                raise ProteinException(f'Passed Site [{site_object}] not found in {self}')


    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sites_by_position(self, position: int, wiggle: int = ..., return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def get_sites_by_position(self, position: int, wiggle: int = ..., *, return_list: Literal[True]) -> list[Site]: ...

    @overload
    def get_sites_by_position(self, position: int, wiggle: int = ..., return_list: bool = ...) -> dict[int, list[Site]] | list[Site]: ...

    def get_sites_by_position(self, position: int, wiggle: int = 0, return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Get all sites at a specific position

        Parameters
        ---------------
        position : int
            Residue position of interest (position in sequence)

        wiggle : int (default = 0)
            Value +/- the position (i.e. lets you look at sites around a 
            specific position)

        return_list : bool
            By default, the flag returns a dictionary, which is conveninet as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.

        Returns
        -----------
        dict 
            Returns a dictionary where the key is a position (location) and the 
            value is a list of one or more sites at that position.

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.

        """

        return self.get_sites_by_range(position, position, wiggle, return_list)


    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sites_by_range(self, start: int, end: int, wiggle: int = ..., return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def get_sites_by_range(self, start: int, end: int, wiggle: int = ..., *, return_list: Literal[True]) -> list[Site]: ...

    @overload
    def get_sites_by_range(self, start: int, end: int, wiggle: int = ..., return_list: bool = ...) -> dict[int, list[Site]] | list[Site]: ...

    def get_sites_by_range(self, start: int, end: int, wiggle: int = 0, return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Get all sites within a certain range.

        Parameters
        ---------------
        start : int
            Start of region of interest (position in sequence)

        end : int
            End of region of interest (position in sequence)

        wiggle : int (default = 0)
            Value +/- at the edges that are included. 

        return_list : bool
            By default, the flag returns a dictionary, which is conveninet as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.

        Returns
        -----------

        dict 
            Returns a dictionary where the key is a position (location) and the 
            value is a list of one or more sites at that position.

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.

        """
       
        return_dict = {}

        # check the start, end, and wiggle values are valid (and cast to int)
        (start, end, wiggle) = self._check_range_is_valid(start, end, wiggle)


        # recal p1 and p2 should be in real-world indices 
        p1 = max(1, start - wiggle)
        p2 = min(end + wiggle, self._len)

        # recall we need +1 offset so we go to the end - positions/ranges are inclusive
        # when talking about proteins
        # note we copy each list so the caller cannot mutate the Protein's 
        # internal book-keeping (e.g. by removing Sites while iterating)
        for j in range(p1, p2+1):
            if j in self._sites:
                return_dict[j] = list(self._sites[j])


        if return_list:
            # the list comprehension here flattens the returned list
            return [i for sublist in list(return_dict.values()) for i in sublist]
        else:
            return return_dict


    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sites_by_type(self, site_types: str | list[str], return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def get_sites_by_type(self, site_types: str | list[str], return_list: Literal[True]) -> list[Site]: ...

    @overload
    def get_sites_by_type(self, site_types: str | list[str], return_list: bool) -> dict[int, list[Site]] | list[Site]: ...

    def get_sites_by_type(self, site_types: str | list[str], return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Get a set of sites that match a specified site-type.

        Parameters
        ------------------
    
        site_types : string or list of strings
            One or more possible site_types that may be found in the protein. 
            Either a single string or a list of strings can be passed, 
            allowing for one or more sites to be grouped together

        return_list : bool
            By default, the flag returns a dictionary, which is conveninet as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.

        Returns 
        ----------
        dict 
            Returns a dictionary where the key is a position (location) and the 
            value is a list of one or more sites at that position that match 
            the site type of interest.

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.
        
        """

        return_dict = self.__site_by_type_internal(self._sites, site_types)

        if return_list:

            # the list comprehension here flattens the returned list
            return [i for sublist in list(return_dict.values()) for i in sublist]
        else:
            return return_dict
        
        

    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sites_by_type_and_range(self, site_types: str | list[str], start: int, end: int, wiggle: int = ..., return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def get_sites_by_type_and_range(self, site_types: str | list[str], start: int, end: int, wiggle: int = ..., *, return_list: Literal[True]) -> list[Site]: ...

    @overload
    def get_sites_by_type_and_range(self, site_types: str | list[str], start: int, end: int, wiggle: int = ..., return_list: bool = ...) -> dict[int, list[Site]] | list[Site]: ...

    def get_sites_by_type_and_range(self, site_types: str | list[str], start: int, end: int, wiggle: int = 0, return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Returns a set of sites that match both a type of interest and are 
        found in the range provided. 
    
        Parameters
        ------------------
    
        site_types : string or list of strings
            One or more possible site_types that may be found in the 
            protein. Either a single string or a list of strings can be 
            passed, allowing for one or more sites to be grouped together.

        start : int
            Start residue that defines start of region to be examined

        end : int
            End reidue that defines end of region to be examined

        wiggle : int (default = 0)
            Value that adds slack to the start/end positions symmetrically
            around the start and end positions.

        return_list : bool
            By default, the flag returns a dictionary, which is conveninet as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.


        Returns 
        ----------
        dict 
            Returns a dictionary where the key is a position (location) and the 
            value is a list of one or more sites at that position that match 
            the site type of interest.

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.
      
        """

        # first get sites within the range
        initial_dict = self.get_sites_by_range(start, end, wiggle)
        
        # and then subselect sites of the right type
        return self.__site_by_type_internal(initial_dict, site_types, return_list=return_list)



    ## ------------------------------------------------------------------------
    ##
    @overload
    def __site_by_type_internal(self, indict: dict[int, list[Site]], site_types: str | list[str], return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def __site_by_type_internal(self, indict: dict[int, list[Site]], site_types: str | list[str], return_list: bool) -> dict[int, list[Site]] | list[Site]: ...

    def __site_by_type_internal(self, indict: dict[int, list[Site]], site_types: str | list[str], return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Internal function that allows a subset of sites to be selected 
        based  on the passed site_type(s).

        Parameters
        ------------------
        site_types : string or list of strings
            One or more possible site_types that may be found in the 
            protein. Either a single string or a list of strings can be 
            passed, allowing for one or more sites to be grouped together.

        return_list : bool
            By default, the flag returns a dictionary, which is conveninet as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.


        Returns
        -----------
        dict 
            Returns a dictionary where the key is a position (location) and 
            the value is a list of one or more sites at that position 
            that match the site type of interest. This is exactly the 
            same structure as the  self._sites dictionary, just filtered 
            for a specific site_type.

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.

        """

        # function that allows site_types to be either a string or a list
        # of strings so one or more sity_types can be passed
        site_types = general_utilities.string_to_list_of_strings(site_types)

        return_dict: dict[int, list[Site]] = {}

        # for each key (which reflects a site position in the passed dictionary)
        # note we walk the positions in order so results are sorted N- to 
        # C-terminal, consistent with Protein.sites
        for i in sorted(indict):

            # for each site found in the list associated with that position
            for site_object in indict[i]:

                # for the one or more site types in the site_types list
                for ST in site_types:

                    # if that site type matches the target type
                    if site_object.site_type == ST:

                        # add that site to a new dictionary
                        if i in return_dict:
                            return_dict[i].append(site_object)
                        else:
                            return_dict[i] = [site_object]


        if return_list:

            # the list comprehension here flattens the returned list
            return [i for sublist in list(return_dict.values()) for i in sublist]
        else:
            return return_dict
        

    ## ------------------------------------------------------------------------
    ##
    def __repr__(self) -> str:
        return f"| Protein: {self.unique_ID} - L={int(self._len)}, #t={len(self._tracks)}, #d={len(self._domains)}, #s={sum(len(v) for v in self._sites.values())}, #a={len(self._attributes)} |"
        


    ## ------------------------------------------------------------------------
    ##
    def __len__(self) -> int:
        return self._len
        
