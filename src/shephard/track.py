"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import TYPE_CHECKING, Any, Literal, TypeVar, overload

from . exceptions import TrackException
from . import general_utilities

if TYPE_CHECKING:
    from .protein import Protein

# type of a single element of a Track's data (a float for a values track, a
# str for a symbols track), so the internal region function can be typed once
# for both
_TrackElement = TypeVar('_TrackElement', float, str)

# <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
# Class that defines a Site in sequence
#
class Track:
    
    def __init__(self, name: str, protein: Protein, values: Iterable[float] | None = None, symbols: str | Iterable[str] | None = None, attribute_dictionary: dict[str, Any] | None = None) -> None:

        """
        Tracks define information that maps along a protein sequence.

        A Track is, fundamentally, a vector which is the length of the 
        sequence. This could be an way to re-code the amino acid sequence, 
        or reflect some kind of sliding window analysis.
        
        Tracks can can either define a set of symbols that convert residues 
        to symbols (i.e. discrete classifications) or values (i.e. floating 
        number values associated with each position). Note that Tracks 
        CANNOT define both symbolic and numerical data (i.e. must be one or 
        the other).
    
        Parameters
        ------------
        
        name : string
            Defines the name of the track. This can be any value, but should
            be something that makes sense. The name can be used by analysis 
            routines.
                    
        protein : Protein object
            the protein from which the track is being added to
        
        values : iterable of numerical values (default = None)
            This iterable is passed over and convert into a list of floats. 
            Must be same length as the number of residues in the protein.
        

        symbols : string, or list/tuple/np.ndarray of strings (default = None)
            Symbols assigned to the track (a string is split into one 
            symbol per character). Must be same length as the number of 
            residues in the protein.      
                
        attribute_dictionary : dict (default = None)
            The attribute_dictionary provides a key-value pairing for 
            arbitrary information. This could include different types of 
            identifies, track generator functions, a set of Track partners, 
            or anything else one might wish to associated with the track 
            as a whole.
        
        """

        # if values were provided for the track...
        if values is not None:

            # cannot have symbols and values!
            if symbols is not None:
                raise TrackException(f'Added tracks must be include either symbols or values but not both [Track={name}, Protein={protein}]')

            # a string is iterable, but is never a valid set of values
            if isinstance(values, str):
                raise TrackException(f'Track values must be a list (or array) of numbers, not a string - did you mean to pass symbols? [Track={name}, Protein={protein}]')

            # convert values to a list (so generators, tuples and numpy
            # arrays all work) - a scalar raises here rather than a raw 
            # TypeError from len()
            try:
                values = list(values)
            except TypeError:
                raise TrackException(f'Track values must be a list (or array) of numbers, but got an object of type [{type(values).__name__}] [Track={name}, Protein={protein}]')
                
            # check the values provided is the same length as the number of residues - if not raise an exception
            if len(protein.sequence) != len(values):
                raise TrackException(f'Track length of {len(values)} does not match protein length of {len(protein.sequence)} (values track)\nTrack = {name}\nProtein={protein!s}')

            # convert values to list of floats. Note we catch TypeError as 
            # well as ValueError, since e.g. float(None) raises the former
            try:                
                values = [float(i) for i in values]
                
                # add leading zero for index purposes
                values = [0.0] + values
            except (ValueError, TypeError):
                raise TrackException(f'Unable to convert the values passed into a list of floats [Track={name}, Protein={protein}]')
            track_type = 'values'


        # if the symbols were provided
        elif symbols is not None:

            # if we passed a string convert to a list
            if isinstance(symbols, str):
                symbols = list(symbols)

            # tuples and numpy arrays (and any other non-string sequence) 
            # are converted to a list; a scalar is an error
            elif not isinstance(symbols, list):
                try:
                    symbols = list(symbols)
                except TypeError:
                    raise TrackException(f'Unable to convert passed symbols track to a list of symbols. Symbols track should be either a list of symbols or a string. [Track={name}, Protein={protein}]')

            # check lengths match up
            if len(protein.sequence) != len(symbols):
                raise TrackException(f'Track length (symbols) does not match protein length\nTrack: {name}, length={len(symbols)}\nProtein: {protein}')

            # a missing symbol is an error (as a missing value is). Note it 
            # could not be saved anyway - it would be written to a Tracks 
            # file as the string 'None'
            if any(symbol is None for symbol in symbols):
                raise TrackException(f'Track symbols cannot be None [Track={name}, Protein={protein}]')

            # symbols are strings (as Site symbols are), so e.g. an array of
            # integers is converted in the same way values are cast to floats
            symbols = [str(symbol) for symbol in symbols]

            # add leading ('-') for index purposes
            symbols = ['-'] + symbols 
            track_type = 'symbols'


        # if NEITHER symbols nor track were provided through an exception
        if symbols is None and values is None:
            raise TrackException(f'Empty track provided [Track={name}, Protein={protein!s}')

            
        # set attribute dictionary IF a dictionary was passed. Note we take a
        # (shallow) copy so annotations built from the same dictionary do not
        # end up sharing (and mutating) it
        if isinstance(attribute_dictionary, dict):

            # every attribute name must be one that can be written to (and
            # read back from) a SHEPHARD file
            general_utilities.check_attribute_names_can_be_written(attribute_dictionary, TrackException)

            self._attributes: dict[Any, Any] = dict(attribute_dictionary)

        # set dictionary to an empty dictionary if none was passed
        elif attribute_dictionary is None:
            self._attributes = {}

        else:
            raise TrackException('[FATAL]: If provided, Track attribute must a dictionary')

        self._values: list[float] | None = values
        self._symbols: list[str] | None = symbols
        self._name = name
        self._protein = protein
        self._track_type = track_type

        # update track name types
        protein.proteome.__update_track_names(self._name, self._track_type)  # type: ignore[attr-defined]  # name-mangled hook, defined in Proteome as _Track__update_track_names


    ## ------------------------------------------------------------------------
    ##
    @property
    def name(self) -> str:
        """
        **[Property]**: Returns the track name
        """
        return self._name


    ## ------------------------------------------------------------------------
    ##
    @property
    def track_type(self) -> str:
        """
        **[Property]**: Returns the track type. Will always be one of 'values'
        or 'symbols'.
        """
        return self._track_type

    ## ------------------------------------------------------------------------
    ##
    @property
    def values(self) -> list[float] | None:
        """
        **[Property]**: Returns a list that matches the complete set of values
        for this track. If no values are assigned returns None
        """
        if self._values is None:
            return None
        else:
            return self._values[1:]

    ## ------------------------------------------------------------------------
    ##
    @property
    def symbols(self) -> list[str] | None:
        """
        **[Property]**: Returns a list that matches the complete set of symbols
        for this track. If no symbols are assigned returns None
        """
        if self._symbols is None:
            return None
        else:
            return self._symbols[1:]

    ## ------------------------------------------------------------------------
    ##
    @property
    def protein(self) -> Protein:
        """
        **[Property]**: Returns the Protein that this Track is associated with
        """
        return self._protein


    ## ------------------------------------------------------------------------
    ##
    @overload
    def values_region(self, start: int, end: None = ...) -> float: ...

    @overload
    def values_region(self, start: int, end: int) -> list[float]: ...

    def values_region(self, start: int, end: int | None = None) -> list[float] | float:
        """
        Returns a single value or a subregion of values, depending on if
        a start and end position are provided or just a start position

        Parameters
        ----------
        start : int
            Starting position of interest

        end : int
            Ending position of interest. If not provided then only the
            value at the start position is returned.

        Returns
        --------
        list or float
            Returns a list of values that maps to the residues in the 
            intervening region defined by start and end (inclusive), or a 
            single value if only start was passed.

        """

        # a symbols track has no values to slice into, so say so rather than
        # letting a TypeError ('NoneType' is not subscriptable) escape
        if self._values is None:
            raise TrackException(f'Requesting values from a symbols track [{self!s}] - try symbols_region()')

        return self.__region(self._values, start, end)
            
        
        

    ## ------------------------------------------------------------------------
    ##
    @overload
    def symbols_region(self, start: int, end: None = ...) -> str: ...

    @overload
    def symbols_region(self, start: int, end: int) -> list[str]: ...

    def symbols_region(self, start: int, end: int | None = None) -> list[str] | str:
        """
        Returns a single symbol or a subregion of symbols, depending on if
        a start and end position are provided or just a start position.

        Parameters
        ----------
        start : int
            Starting position of interest.

        end : int
            Ending position of interest. If not provided then only the
            symbol at the start position is returned.

        Returns
        --------
        list or str
            Returns a list of symbols that maps to the residues in the
            intervening region defined by start and end (inclusive), or a
            single symbol if only start was passed.

        """

        # ... and symmetrically, a values track has no symbols to slice into
        if self._symbols is None:
            raise TrackException(f'Requesting symbols from a values track [{self!s}] - try values_region()')

        return self.__region(self._symbols, start, end)


    ## ------------------------------------------------------------------------
    ##
    def __region(self, data: list[_TrackElement], start: int, end: int | None) -> list[_TrackElement] | _TrackElement:
        """
        Internal function that validates start/end positions and returns the
        corresponding region of the passed (sentinel-prefixed) data list.

        Parameters
        ----------
        data : list
            Either self._values or self._symbols.

        start : int
            Starting position of interest.

        end : int or None
            Ending position of interest (inclusive). If None only the element
            at start is returned.

        Returns
        --------
        list or single element
            The requested region (or single element).

        """

        # note _check_position_is_valid validates and casts each position 
        # (so e.g. np.float64(2.0) works, while 2.5 raises), and the error
        # message names the offending position
        start = self._protein._check_position_is_valid(start, helper_string=f'Invalid start position [{start}] passed to track {str(self)}')

        if end is None:
            return data[start]

        end = self._protein._check_position_is_valid(end, helper_string=f'Invalid end position [{end}] passed to track {str(self)}')

        if start > end:
            raise TrackException(f'Invalid region passed to track {str(self)}: start [{start}] is after end [{end}]')

        return data[start:end+1]



    ## ------------------------------------------------------------------------
    ##
    @overload
    def value(self, position: int, safe: Literal[True] = ...) -> float: ...

    @overload
    def value(self, position: int, safe: bool) -> float | None: ...

    def value(self, position: int, safe: bool = True) -> float | None:
        """
        Returns a single value from the passed position.

        Parameters
        ----------
        position : int
            Starting position of interest.

        safe : bool (default = True)
            Flag which if true with throw an exception if a
            value is requested from a symbol track.

        Returns
        --------
        float or None
            Returns a value associated with the passed position

        """
        # note we test self._values directly - the values property returns a
        # copy of the whole track, which made every call O(L)
        if self._values is None:
            if safe:
                raise TrackException('Requesting value from a symbols track')
            else:
                return None

        position = self._protein._check_position_is_valid(position, helper_string = f'Invalid position [{position}] passed to track {str(self)}')
        return self._values[position]


    ## ------------------------------------------------------------------------
    ##
    @overload
    def symbol(self, position: int, safe: Literal[True] = ...) -> str: ...

    @overload
    def symbol(self, position: int, safe: bool) -> str | None: ...

    def symbol(self, position: int, safe: bool = True) -> str | None:
        """
        Returns a single symbol from the passed position.

        Parameters
        ----------
        position : int
            Starting position of interest.

        safe : bool (default = True)
            Flag which if true with throw an exception if a
            symbol is requested from a values track.

        Returns
        --------
        str or None
            Returns a symbol associated with the passed position

        """
        if self._symbols is None:
            if safe:
                raise TrackException('Requesting symbol from a values track')
            else:
                return None

        position = self._protein._check_position_is_valid(position, helper_string = f'Invalid position [{position}] passed to track {str(self)}')
        return self._symbols[position]


      
    ## ------------------------------------------------------------------------
    ##      
    def __repr__(self) -> str:
        return f"Track [name: {self.name}] associated with protein {self.protein}"

    ## ------------------------------------------------------------------------
    ##      
    def __len__(self) -> int:
        return len(self._protein)

    
    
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
        **[Property]**: Provides a list of the keys associated with every 
        attribute associated with this Track.

        Returns
        -------
        list
            returns a list of the attribute keys associated with the protein. 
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

        NOTE: Track attributes cannot be loaded or saved to file when
        Tracks are read/written via interfaces.si_tracks.

        
        Parameters
        ----------------
        name : str
            The attribute name. A list of valid names can be found by 
            calling the  ``<Track>.attributes`` (which returns a list 
            of the valid names).
            

        safe : bool (default = True)
            Flag which if true will throw an exception if the requested 
            attribute is missing. If False, None is returned instead.
                        
        Returns
        ---------
        Unknown 
            Will either return whatever was associated with that attribute 
            (which could be anything) or None if that attribute is missing.
        """

        # if name is in the _atributes dictionary the  return
        if general_utilities.is_hashable(name) and name in self._attributes:
            return self._attributes[name]
        else:

            # else if safe was passed raise an exception if that attribute was missing
            if safe:
                raise TrackException(f'Requesting attribute [{name}] from Track [{self!s}] but this attribute has not been assigned')

            # if safe not passed just return None
            else:
                return None
                


    ## ------------------------------------------------------------------------
    ##
    def add_attribute(self, name: str, val: Any, safe: bool = True) -> None:
        """
        Function that adds an attribute. Note that if safe is true, this 
        function will raise an exception if the attribute is already 
        present. If safe=False, then an existing value will be 
        overwritten.

        NOTE: Track attributes cannot be loaded or saved to file when
        Tracks are read/written via interfaces.si_tracks.

        Parameters
        ----------------

        name : str
            The parameter name that will be used to identify it. Cannot be
            empty, or start or end with whitespace, as such a name could
            not be read back from a SHEPHARD file.

        val : <anything>
            An object or primitive we wish to associate with this attribute

        safe : bool (default = True)
            Flag which if True with throw an exception if an attribute with 
            the same name already exists, otherwise the newly introduced 
            attribute will overwrite the previous one.

        Returns
        ---------
            None - but adds an attribute to the calling object.

        """

        if safe:
            if general_utilities.is_hashable(name) and name in self._attributes:
                raise TrackException(f"Trying to add attribute [{name}={val}] to Track [{self!s}] but this attribute is already set.\nPossible options are: {self._attributes.keys()!s}")
                
        # attributes are stored in a dictionary, so the name must be hashable
        if not general_utilities.is_hashable(name):
            raise TrackException(f'An attribute name must be hashable (e.g. a string), but got an object of type [{type(name).__name__}]')

        # the name must be one that can be written to (and read back from) a
        # SHEPHARD file
        general_utilities.check_name_can_be_written(name, TrackException, 'An attribute name')

        self._attributes[name] = val


    ## ------------------------------------------------------------------------
    ##
    def remove_attribute(self, name: str, safe: bool = True) -> None:
        """
        Function that removes a given attribute from the Track based on the 
        passed attribute name. If the passed attribute does not exist or is not 
        associate with the Track then this will trigger an exception 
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
                raise TrackException(f'Passed attribute [{name}] not found in {self}')
        else:
            del self._attributes[name]
