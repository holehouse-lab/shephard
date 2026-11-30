"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Literal, overload

from . import general_utilities
from . import sequence_utilities
from .exceptions import SiteException

if TYPE_CHECKING:
    from .domain import Domain
    from .protein import Protein


# <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
# Class that defines a Site in sequence
#
class Site:
    
    def __init__(self, position: int, site_type: str, protein: Protein, symbol: str | None = None, value: float | None = None, attributes: dict[str, Any] | None = None) -> None:

        """
        Sites are defined sub-positions within a protein that map to a 
        specific residue.
    
        Proteins contain a list of 0 or more sites, and each site is 
        associated with the protein it originates from via the linking 
        protein object.


        Parameters
        -------------

        position : int
            Position in sequence associated with this site

        site_type :  str
            Identifier for the site type

        protein : Protein
            Protein object for which this site is part of
        
        symbol : str (default = None)
            Symbol associated with the site - a string-based representation 
            of something specific to the site. For a mutation that could be 
            the residue the native residue mutates to, for example. 

        value : float (default = None)
            Value associated with the site - a numerical value (cast to a 
            float). 
        
        attributes : dict (default = None)
            The attributes dictionary provides a key-value pairing for 
            arbitrary information. This could include different types of 
            identifies, track generator functions, a set of Site partners, 
            or anything else one might wish to associated with the track as 
            a whole. 
        
        """


        # absolute position in protein associated with the site
        self._position: int = general_utilities.cast_position(position, SiteException)
        
        # reference to the protein object from which the site was taken
        self._protein   = protein

        # the site type identifier
        self._site_type = str(site_type)

        # a numerical value associated with the site. Note a value that 
        # cannot be cast to a float raises a SiteException (previously the 
        # base ShephardException, which the interfaces did not catch)
        self._value: float | None = general_utilities.cast_or_none(value, float, SiteException)

        # a symbol associated with the site
        self._symbol: str | None = general_utilities.cast_or_none(symbol, str, SiteException)

        # verify that the attributes dictionary is a dictionary
        general_utilities.variable_is_dictionary(attributes, SiteException, 'attributes argument passed is not a dictionary', or_none=True)

        # every attribute name must be one that can be written to (and read back
        # from) a SHEPHARD file
        general_utilities.check_attribute_names_can_be_written(attributes, SiteException)

        # note we take a (shallow) copy so annotations built from the same
        # attributes dictionary do not end up sharing (and mutating) it
        if attributes is None:
            self._attributes: dict[Any, Any] = {}
        else:
            self._attributes = dict(attributes)

        # update the proteome if this is a novel type of site
        protein.proteome.__update_site_types(self._site_type)  # type: ignore[attr-defined]  # name-mangled hook, defined in Proteome as _Site__update_site_types


    ## ------------------------------------------------------------------------
    ##
    @property
    def residue(self) -> str:
        """
        Returns the amino acid residue associated with the site position as
        a string.
        """
        return self._protein.residue(self._position)


    ## ------------------------------------------------------------------------
    ##
    @property
    def position(self) -> int:
        """
        Returns the actual sequence indexed position as an int (recall protein
        indexing starts at 1).
        """
        return self._position


    ## ------------------------------------------------------------------------
    ##
    @property
    def protein(self) -> Protein:
        """
        Return the Protein object this site is found within
        """
        return self._protein


    ## ------------------------------------------------------------------------
    ##
    @property
    def site_type(self) -> str:
        """
        Returns the site type (string)
        """
        return self._site_type


    ## ------------------------------------------------------------------------
    ##
    @property
    def symbol(self) -> str | None:
        """
        Returns the symbol associated with this site. Note a symbol is either
        None or a str type.
        """
        return self._symbol


    ## ------------------------------------------------------------------------
    ##
    @property
    def value(self) -> float | None:
        """
        Returns the value associated with this site. Note a value is either
        None or a float type.
        """
        return self._value

    ## ------------------------------------------------------------------------
    ##
    def update_site_value(self, new_value: float | None) -> None:
        """
        Function that updates the site value. Values must be
        numerical (float) or None.
        
        Parameters
        -----------
        new_value : float (or None)
            Updated value

        Returns
        -----------
        None
            Nothing but sets the value to be the new value

        """
        self._value = general_utilities.cast_or_none(new_value, float, SiteException)

    ## ------------------------------------------------------------------------
    ##
    def update_site_symbol(self, new_symbol: str | None) -> None:
        """
        Function that updates the site symbol. The symbol must be
        a string (or None, which clears the symbol).

        Parameters
        -----------
        new_symbol : str (or None)
            Updated symbol

        Returns
        -----------
        None
            Nothing but sets the symbol to be the new symbol

        """
        if new_symbol is None:
            self._symbol = None
        else:
            self._symbol = str(new_symbol)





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
        attribute associated with this Site.        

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
        
        

        Parameters
        ----------------
        name : str
             The attribute name. A list of valid names can be found by 
             calling the ``<Site>.attributes`` (which returns a list 
             of the valid names)
             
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
                raise SiteException(f'Requesting attribute [{name}] from Site [{self!s}] but this attribute has not been assigned') 

            # if safe not passed just return None
            else:
                return None
                


    ## ------------------------------------------------------------------------
    ##
    def add_attribute(self, name: str, val: Any, safe: bool = True) -> None:
        """
        Function that adds an attribute. Note that if safe is true, this 
        function will raise an exception if the attribute is already present. 
        If safe=False, then an existing value will be overwritten.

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
            None - but adds an attribute to the calling object

        """

        if safe:
            if general_utilities.is_hashable(name) and name in self._attributes:
                raise SiteException(f"Trying to add attribute [{name}={val}] to Site [{self!s}] but this attribute is already set.\nPossible options are: {self._attributes.keys()!s}")
                
        # attributes are stored in a dictionary, so the name must be hashable
        if not general_utilities.is_hashable(name):
            raise SiteException(f'An attribute name must be hashable (e.g. a string), but got an object of type [{type(name).__name__}]')

        # the name must be one that can be written to (and read back from) a
        # SHEPHARD file
        general_utilities.check_name_can_be_written(name, SiteException, 'An attribute name')

        self._attributes[name] = val


    ## ------------------------------------------------------------------------
    ##
    def remove_attribute(self, name: str, safe: bool = True) -> None:
        """
        Function that removes a given attribute from the Site based on the 
        passed attribute name. If the passed attribute does not exist or is not 
        associate with the Site then this will trigger an exception 
        unless safe=False.

        Parameters
        ----------------

        name : str
            The attribute name that will be used to identify it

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
                raise SiteException(f'Passed attribute [{name}] not found in {self}')
        else:
            del self._attributes[name]
        
        

    ## ------------------------------------------------------------------------
    ##
    def get_local_sequence_context(self, offset: int = 5) -> str:
        """
        Returns the local amino acid context around a residue +/- the offset
        provided.
        
        Note that the offset extends to the start/end of sequence and then 
        silently truncates.
        
        Parameters
        -----------
        offset : int
            Defines the +/- region around the position which is used to 
            define the local sequence context.
            

        Returns
        --------
        str
            Returns an amino acid sequence that corresponds to the local 
            sequence context around the site of interest
        """

        return self._protein.get_sequence_context(self.position, offset)    



    #######################################
    ##                                   ##
    ##        SITE domain FUNCTIONS      ##
    ##                                   ##
    #######################################

    ## ------------------------------------------------------------------------
    ##      
    def get_domains(self, offset: int = 0, safe: bool = True) -> list[Domain]:
        """
        Function that returns the set of domains that the site lies within. The
        oofset parameter defines the wiggle room +/- that is tolerated, but
        defaults to 0.         

        Parameters
        --------------

        offset : int (default = 0)
            +/- values around the site from which regions are taken.

        safe : bool (default = True)
            Not currently used; retained for backwards compatibility.

        Returns
        ----------
        list
            Returns a list of domain objects for which this site can be found
            in or near

        """
        
        valid_domains: list[Domain] = []

        # validate the offset up front (get_bounding_sites does this, but is 
        # only reached if the protein has at least one domain, so a bad 
        # offset raised or returned an empty list depending on the protein)
        sequence_utilities.get_bounding_sites(self.position, offset, self._protein._len)

        for domain in self.protein.domains:

            # get start and end positions with offset
            (p1, p2) = sequence_utilities.get_bounding_sites(domain.start, offset, self._protein._len)
            start = p1
            
            (p1, p2) = sequence_utilities.get_bounding_sites(domain.end, offset, self._protein._len)
            end = p2

            if start <= self.position and end >= self.position:
                valid_domains.append(domain)

        return valid_domains



    #######################################
    ##                                   ##
    ##        SITE TRACK FUNCTIONS       ##
    ##                                   ##
    #######################################

    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_values(self, name: str, offset: int = ..., safe: Literal[True] = ...) -> list[float]: ...

    @overload
    def get_track_values(self, name: str, offset: int = ..., safe: bool = ...) -> list[float] | None: ...

    def get_track_values(self, name: str, offset: int = 0, safe: bool = True) -> list[float] | None:
        """
        Function that returns the region of a protein's values- track 
        associated with this site, +/- some offset.
        
        If the track name is missing and safe is True, this will throw 
        an exception, otherwise (if safe=False) then if the track is 
        missing the function returns None.


        Parameters
        --------------
        
        name : str
            Track name

        offset : int (default = 0)
            +/- values around the site from which regions are taken

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, else 
            they just return None


        Returns
        ----------
        list or None
            Returns a list of floats that corresponds to the set of
            residues around the site of interest


        """

        (p1, p2) = sequence_utilities.get_bounding_sites(self._position, offset, self._protein._len)


        # because calling values_region only makes sense IF the track exists, we have to split
        # this into two operations. Note this throws an exception if safe=True and the track
        # does not exist
        t = self._protein.track(name, safe)

        if t is None:
            return None

        # a symbols track has no values to slice into, so give a clear error
        # rather than letting a TypeError escape (this mirrors how Domains
        # handle the same mistake)
        if t.track_type != 'values':
            raise SiteException(f'Requesting values from Track [{name}], but this is a symbols track - try get_track_symbols()')

        return t.values_region(p1, p2)


    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_value(self, name: str, safe: Literal[True] = ...) -> float: ...

    @overload
    def get_track_value(self, name: str, safe: bool) -> float | None: ...

    def get_track_value(self, name: str, safe: bool = True) -> float | None:
        """
        Function that returns the value associated with the track at
        the residue position associated with this site.

        If the track name is missing and safe is True, this will throw 
        an exception, otherwise (if safe=False) then if the track is 
        missing the function returns None.


        Parameters
        --------------
        
        name : str
            Track name

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, else 
            they just return None

        Returns
        ----------
        float or None
            Returns the value associated with the track of interest
            at this site.

        """
        v = self.get_track_values(name, offset=0, safe=safe)
        if v is None:
            return None
        return v[0]


    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_symbols(self, name: str, offset: int = ..., safe: Literal[True] = ...) -> list[str]: ...

    @overload
    def get_track_symbols(self, name: str, offset: int = ..., safe: bool = ...) -> list[str] | None: ...

    def get_track_symbols(self, name: str, offset: int = 0, safe: bool = True) -> list[str] | None:
        """
        Function that returns the region of a protein's symbols track 
        associated with this site.
                
        If a Track of this name is not associated with the underlying
        protein and safe is True, this will throw an exception, 
        otherwise (if safe=False) then if the track is missing the 
        function returns None.

        Parameters
        --------------
        
        name : str
            Track name

        offset : int (default = 0)
            +/- values around the site from which regions are taken

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, 
            else they just return None


        Returns
        ----------
        list or None
            Returns a list of strs that corresponds to the set of
            residues around the site of interest.
        """

        (p1, p2) = sequence_utilities.get_bounding_sites(self._position, offset, self._protein._len)

        # because calling symbols_region only makes sense IF the track exists, we have to split
        # this into two operations. Note this throws an exception if safe=True and the
        # track does not exist
        t = self._protein.track(name, safe)

        if t is None:
            return None

        # ... and symmetrically, a values track has no symbols to slice into
        if t.track_type != 'symbols':
            raise SiteException(f'Requesting symbols from Track [{name}], but this is a values track - try get_track_values()')

        return t.symbols_region(p1, p2)


    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_symbol(self, name: str, safe: Literal[True] = ...) -> str: ...

    @overload
    def get_track_symbol(self, name: str, safe: bool) -> str | None: ...

    def get_track_symbol(self, name: str, safe: bool = True) -> str | None:
        """
        Function that returns the symbol associated with the track at
        the residue position associated with this site.
                
        If a Track of this name is not associated with the underlying
        protein and safe is True, this will throw an exception, 
        otherwise (if safe=False) then if the track is missing the 
        function returns None.

        Parameters
        --------------
        
        name : str
            Track name

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, 
            else they just return None

        Returns
        ----------
        str or None
            Returns the string associated with the symbol at this site

        """

        v = self.get_track_symbols(name, offset=0, safe=safe)
        if v is None:
            return None
        return v[0]


    ## ------------------------------------------------------------------------
    ##
    def __repr__(self) -> str:
        return f"|Site: {self._site_type} @ {int(self.position)} in protein {self.protein.unique_ID}"
    
    
