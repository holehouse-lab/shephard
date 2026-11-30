"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
 

"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Literal, overload

from . import sequence_utilities
from .exceptions import DomainException, TrackException
from . import general_utilities
from .tools import domain_tools

if TYPE_CHECKING:
    from .protein import Protein
    from .site import Site

# <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
# Class that defines a sequence region 
#
class Domain:

    ## ------------------------------------------------------------------------
    ##          
    def __init__(self, start: int, end: int, protein: Protein, domain_type: str, domain_name: str, attributes: dict[str, Any] | None = None) -> None:
        """
        Domains are defined sub-regions within a protein. 
    
        Proteins contain a list of 0 or more domains, and each domain is 
        associated with the protein it originates from via the linking 
        protein object.
        
        Domains are indexed using the same indexing as the overall protein 
        sequence (i.e. a protein does not automatically start from 1), and 
        as such the 'native' sequence indexing should be used for working 
        with Proteins. This is a long-winded way of saying position X refers 
        to the same residue regardless of if it's taken from the Protein 
        or Domain or Track object.
        
        Parameters
        -------------

        start : int
            Start position in sequence (recall we index from 1)

        end : int
            End position in sequence (recall we index from 1)

        protein : Protein
            Protein object for which this Domain is part of

        domain_type :  str
            Name of the domain type - can be any free-form string

        domain_name : str
            The name used as an index by the associated protein to identify 
            this domain. This is ONLY used such that you can re-reference a 
            domain back to the protein if needed.

        attributes : dict (default = None)
            Dictionary where key/value pairs allow a Domain to have
            arbitrary metadata associated with it.        
        """
        
        # cast (and validate) start and end BEFORE comparing them, so e.g.
        # string positions are not compared lexicographically
        start = general_utilities.cast_position(start, DomainException, name='Domain start')
        end = general_utilities.cast_position(end, DomainException, name='Domain end')

        if start > end:
            raise DomainException(f"Trying to add a domain to protein [{protein!s}] where start site is bigger than the end site (positions: {start}-{end} - this does not work!")

        # check the domain falls within the region
        helper_string=f"Trying to add domain to protein [{protein}] at positions [{start}-{end}] - this falls outside the protein's dimensions [1-{protein._len}]"
        protein._check_position_is_valid(start, helper_string)
        protein._check_position_is_valid(end, helper_string) 

        # assign if all OK
        self._start = start
        self._end   = end

        self._protein = protein         
        self._domain_type = domain_type
        self._domain_name = domain_name

        general_utilities.variable_is_dictionary(attributes, DomainException, f'attributes argument passed to domain {self._domain_type} [{int(self._start)}-{int(self._end)}] in protein {self._protein} is not a dictionary', or_none=True)

        # every attribute name must be one that can be written to (and read back
        # from) a SHEPHARD file
        general_utilities.check_attribute_names_can_be_written(attributes, DomainException)

        # note we take a (shallow) copy so annotations built from the same
        # attributes dictionary do not end up sharing (and mutating) it
        if attributes is None:
            self._attributes: dict[Any, Any] = {}
        else:
            self._attributes = dict(attributes)

        # update unique domain types
        protein.proteome.__update_domain_types(self._domain_type)  # type: ignore[attr-defined]  # name-mangled hook, defined in Proteome as _Domain__update_domain_types


        
    ## ------------------------------------------------------------------------
    ##
    @property
    def attributes(self) -> list[Any]:
        """
        Provides a list of the keys associated with every attribute associated
        with this domain.

        Returns
        -------
        list
            returns a list of the attribute keys associated with the domain. 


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
             calling the ``<Domain>.attributes`` (which returns a list 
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
                raise DomainException(f'Requesting attribute [{name}] from domain [{self!s}] but this attribute has not been assigned') 

            # if safe not passed just return None
            else:
                return None                



    ## ------------------------------------------------------------------------
    ##
    def add_attribute(self, name: str, val: Any, safe: bool = True) -> None:
        """
        Function that adds an attribute. Note that if safe is true, this 
        function will raise an exception if the attribute is already present. 
        If safe=False, then an exisiting value will be overwritten.

        Parameters
        ----------------

        name : str
            Name that will be used to identify the attribute. Cannot be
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
                raise DomainException(f"Trying to add attribute [{name}={val}] to domain [{self!s}] but this attribute is already set.\nPossible options are: {self._attributes.keys()!s}")
                
        # attributes are stored in a dictionary, so the name must be hashable
        if not general_utilities.is_hashable(name):
            raise DomainException(f'An attribute name must be hashable (e.g. a string), but got an object of type [{type(name).__name__}]')

        # the name must be one that can be written to (and read back from) a
        # SHEPHARD file
        general_utilities.check_name_can_be_written(name, DomainException, 'An attribute name')

        self._attributes[name] = val



    ## ------------------------------------------------------------------------
    ##
    def remove_attribute(self, name: str, safe: bool = True) -> None:
        """
        Function that removes a given attribute from the Domain based on the 
        passed attribute name. If the passed attribute does not exist or is not 
        associate with the Domain then this will trigger an exception 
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
                raise DomainException(f'Passed attribute [{name}] not found in {self}')
        else:
            del self._attributes[name]


    ## ------------------------------------------------------------------------
    ##      
    @property
    def start(self) -> int:
        """
        **[Property]**: Returns the start position that defines this domain

        :getter: Returns the start of the domain (indexed from 1) 
        :setter: None
        :type: int

        """

        return self._start



    ## ------------------------------------------------------------------------
    ##      
    @property
    def end(self) -> int:
        """
        **[Property]**: Returns the end position that defines this domain
        """
        return self._end



    ## ------------------------------------------------------------------------
    ##      
    @property
    def protein(self) -> Protein:
        """
        **[Property]**: Returns the Protein that this Domain is associated 
        with
        """
        return self._protein



    ## ------------------------------------------------------------------------
    ##      
    @property
    def sequence(self) -> str:
        """
        **[Property]**: Returns the amino acid sequence associated with 
        this domain
        """
        return self._protein.get_sequence_region(self._start, self._end)



    ## ------------------------------------------------------------------------
    ##      
    @property
    def domain_type(self) -> str:
        """
        Returns the domain type as a string
        """
        return self._domain_type



    ## ------------------------------------------------------------------------
    ##      
    @property
    def domain_name(self) -> str:
        """
        Returns the domain name as generated when added to the protein
        """
        return self._domain_name



    ## ------------------------------------------------------------------------
    ##      
    def update_domain_name(self, new_name: str) -> None:
        """
        Function that updates the domains name. The domain name is the key 
        the parent Protein uses to store the Domain, so the Protein is 
        updated too, which means the Domain can then be retrieved with 
        ``Protein.domain(new_name)`` (and removed with 
        ``Protein.remove_domain()``) as normal.
        
        Parameters
        -----------
        new_name : str
            String passed as new name. Must not be the name of another 
            Domain in the same Protein.

        Returns
        -----------
        None
            Nothing but sets the name to be the new name

        """

        if new_name is None or len(str(new_name).strip()) == 0:
            raise DomainException(f'Cannot rename domain [{self._domain_name}] in protein {self._protein} because the new name is None or an empty string')

        new_name = str(new_name)

        if new_name == self._domain_name:
            return

        protein_domains = self._protein._domains

        if new_name in protein_domains:
            raise DomainException(f'Cannot rename domain [{self._domain_name}] to [{new_name}] because a domain with that name already exists in protein {self._protein}')

        # re-key the Domain inside the Protein (previously only the Domain's
        # own name was changed, so the Protein could no longer find it and it
        # could never be removed). Note we only do this if the Protein really
        # holds this exact Domain under the old name
        if protein_domains.get(self._domain_name, None) is self:
            del protein_domains[self._domain_name]
            protein_domains[new_name] = self

        self._domain_name = new_name




    ######################################
    ##                                  ##
    ##     DOMAIN  FUNCTIONS             #
    ##                                  ##
    ######################################

    
    ## ------------------------------------------------------------------------
    ##      
    def inside_domain(self, position: int) -> bool:
        """
        Function that returns True/False depending on if the provided position
        lies inside the domain.

        Parameters
        ------------
        position : int
            Position in the sequence

        Returns
        -----------
        bool
            Returns True if position is inside the domain region, else False
        

        """
        # validate and cast the position, as the other Domain functions that
        # take a position do (previously 3.5 returned True, and None or a 
        # string raised a raw TypeError)
        position = general_utilities.cast_position(position, DomainException)

        return sequence_utilities.inside_region(self.start, self.end, position)


    ## ------------------------------------------------------------------------
    ##      
    def domain_overlap(self, domain2: Domain) -> bool:
        """
        Function that takes in a second domain and calculates if those two 
        domains overlap at all. This is a binary check and does not compute 
        the extent of overlap.

        Parameters
        ------------
        domain2 : Domain
            The Domain object of interest

        Returns
        -----------
        bool
            Returns True if the domains overlap, False if not. Note this 
            will throw an exception if the domains are from different 
            proteins.

        """
        if not isinstance(domain2, Domain):
            raise DomainException(f'domain_overlap() must be passed a Domain, but got an object of type [{type(domain2).__name__}]')

        return domain_tools.domain_overlap(self, domain2)


    ######################################
    ##                                  ##
    ##     DOMAIN SITE FUNCTIONS        ##
    ##                                  ##
    ######################################

    ## ------------------------------------------------------------------------
    ##
    @property
    def sites(self) -> list[Site]:
        """
        Get list of all sites inside the domain.

        Returns
        --------
        list
            Returns a list of all the sites
        """

        all_sites: list[Site] = []
        sites_dict = self._protein.get_sites_by_range(self.start, self.end)
        for k in sites_dict:
            for local_site in sites_dict[k]:
                all_sites.append(local_site)

        return all_sites


    ## ------------------------------------------------------------------------
    ##
    @property
    def site_positions(self) -> list[int]:
        """
        Get list of the positions inside the domain that have one or more 
        sites.
        
        Returns
        --------
        list
            Returns a list of all the site positions
        """
        return list(self._protein.get_sites_by_range(self.start, self.end).keys())


    ## ------------------------------------------------------------------------
    ##
    def site(self, position: int) -> list[Site]:
        """
        Returns the list of sites that are found at a given position inside
        the domain. This will throw an exception if the position is outside
        the domain or has no sites; the ``Domain.sites`` property or 
        ``Protein.get_sites_by_position()`` offer ways to get sites that 
        do not raise.

        Parameters
        -------------
        position : int
            Defines the position in the sequence we want to interrogate 

        Returns
        ---------
        list
            Returns a list with between 1 and n sites. Will raise an 
            exception if the passed position cannot be found in the 
            codebase. Note the list is a copy of the Protein's internal 
            list, so it is safe to modify.
        """

        ipos = general_utilities.cast_position(position, DomainException)

        if sequence_utilities.inside_region(self.start, self.end, ipos):
            if ipos not in self._protein._sites:
                raise DomainException(f'No sites found at position [{int(ipos)}] in domain [{self!s}]')
            return list(self._protein._sites[ipos])
        else:
            raise DomainException(f'Passed position [{int(ipos)}] is outside of the domain boundaries [{int(self.start)}-{int(self.end)}]')


    ## ------------------------------------------------------------------------
    ##
    @overload
    def get_sites_by_type(self, site_type: str | list[str], return_list: Literal[False] = ...) -> dict[int, list[Site]]: ...

    @overload
    def get_sites_by_type(self, site_type: str | list[str], return_list: Literal[True]) -> list[Site]: ...

    @overload
    def get_sites_by_type(self, site_type: str | list[str], return_list: bool) -> dict[int, list[Site]] | list[Site]: ...

    def get_sites_by_type(self, site_type: str | list[str], return_list: bool = False) -> dict[int, list[Site]] | list[Site]:
        """
        Get dictionary of list of sites inside the domain

        Parameters
        ------------

        site_type : string or list of strings
            The site type identifier for which the function will search 
            for matching sites

        return_list : bool
            By default, the flag returns a dictionary, which is convenient as 
            it makes it easy to index into one or more sites at a specific 
            position in the sequence. However, you may instead want a list 
            of sites, in which case setting return_list will have the function
            simply return a list of sites. As of right now we do not guarentee
            the order of these returned sites.

        
        Returns
        --------

        dict
            Returns a dictionary, where each key-value pair is:

                key - site position (integer)
                value - list of one or more site object

        list
            If return_list is set to True, then a list of Site objects is
            returned instead.

        """

        return self._protein.get_sites_by_type_and_range(site_type, self.start, self.end, return_list=return_list)
        

    #######################################
    ##                                   ##
    ##      DOMAIN TRACK FUNCTIONS       ##
    ##                                   ##
    #######################################

    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_values(self, name: str, safe: Literal[True] = ...) -> list[float]: ...

    @overload
    def get_track_values(self, name: str, safe: bool) -> list[float] | None: ...

    def get_track_values(self, name: str, safe: bool = True) -> list[float] | None:
        """
        Function that returns the region of a protein's values- track 
        associated with this domain.        
        
        If the track name is not found in this protein and safe is True, 
        this will throw an exception, otherwise (if safe=False) then if 
        the track is missing the function will return None.

        Parameters
        --------------
        
        name : str
            Track name

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, else 
            they just return None

        Returns
        ----------
        list or None
            Returns a list of floats that corresponds to the set of
            residues associated with the domain of interest, or None if
            the track does not exist and safe=False.
            

        """
        
        t = self._protein.track(name, safe)

        if t is not None:
            try:
                return t.values_region(self._start, self._end)
            except (TypeError, TrackException):
                if t.track_type != 'values':
                    raise DomainException('Passed associated track has no values - try get_track_symbols')
                else:
                    raise DomainException('Error with passed associated track')
        else:
            return None


    ## ------------------------------------------------------------------------
    ##      
    @overload
    def get_track_symbols(self, name: str, safe: Literal[True] = ...) -> list[str]: ...

    @overload
    def get_track_symbols(self, name: str, safe: bool) -> list[str] | None: ...

    def get_track_symbols(self, name: str, safe: bool = True) -> list[str] | None:
        """
        Function that returns the region of a protein's symbols track 
        associated with this domain.
                
        If the track name is missing and safe is True, this will throw 
        an exception, otherwise (if safe=False) then if the track is 
        missing the function returns None
        
        Parameters
        --------------
        
        name : str
            Track name

        safe : bool (default = True)
            If set to True, missing tracks trigger an exception, else 
            they just return None

        Returns
        ----------
        list or None
            Returns a list of strings that corresponds to the set of
            residues associated with the domain of interest.

        """

        t = self._protein.track(name, safe)
        
        if t is not None:
            try:
                return t.symbols_region(self._start, self._end)
            except (TypeError, TrackException):
                if t.track_type != 'symbols':
                    raise DomainException('Passed associated track has no symbols - try get_track_values')
                else:
                    raise DomainException('Error with passed associated track')
        else:
            return None
        

    ## ------------------------------------------------------------------------
    ##      
    def __repr__(self) -> str:
        return f"|Domain: {self._domain_type} ({int(self.start)}-{int(self.end)}, len={len(self)}) in protein {self.protein.unique_ID}"

    ## ------------------------------------------------------------------------
    ##      
    def __len__(self) -> int:
        return len(self.sequence)

    
            



