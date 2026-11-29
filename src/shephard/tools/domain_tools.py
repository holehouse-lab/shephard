"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import NDArray
from shephard import general_utilities
from shephard import exceptions
from shephard.interfaces.interface_tools import check_protein, check_proteome, check_domain

if TYPE_CHECKING:
    from shephard.domain import Domain
    from shephard.protein import Protein
    from shephard.proteome import Proteome

## ------------------------------------------------------------------------
##
def domain_overlap(domain_1: Domain, domain_2: Domain, check_origin: bool = True) -> bool:
    """
    Given two domains asks if their boundaries overlap. By default
    this expects the two domains in question to be from the same protein
    and checks this. If we dont want to enforce this assumption set
    check_origin to False.

    Parameters
    -----------
    domain_1 : shephard.domain.Domain
        The first domain object of interest

    domain_2 : shephard.domain.Domain
        The first domain object of interest

    check_origin : bool
        Flag that if set to True will cause an exception if domain_1 and
        domain_2 are from different proteins. If set to false, no such
        sanity checks are performed.

    Returns
    ----------
    boolean
        Returns true if the two domains overlap, else returns false
      
    """

    check_domain(domain_1, 'domain_overlap()')
    check_domain(domain_2, 'domain_overlap()')

    if check_origin:
        if domain_1.protein.unique_ID != domain_2.protein.unique_ID:
            raise exceptions.DomainException(f'Examining overlap of {domain_1!s} and {domain_2!s} but these are from different proteins')
            
    return domain_overlap_by_position(domain_1.start, domain_1.end, domain_2.start, domain_2.end)



## ------------------------------------------------------------------------
##
def domain_overlap_fraction(domain_1: Domain, domain_2: Domain, check_origin: bool = True) -> float:
    """
    Given two domains asks what fraction the shorter domain
    overlaps the longer one with.

    Parameters
    -----------
    domain_1 : shephard.domain.Domain
        The first domain object of interest

    domain_2 : shephard.domain.Domain
        The first domain object of interest

    check_origin : bool (default = True)
        Flag that if set to True will cause an exception if domain_1 and
        domain_2 are from different proteins. If set to false, no such
        sanity checks are performed.

    Returns
    ----------
    float
        Returns a float between 0 and 1 that corresponds to what 
        fraction of the shorter domain overlaps with the longer domain.
      
    """

    check_domain(domain_1, 'domain_overlap_fraction()')
    check_domain(domain_2, 'domain_overlap_fraction()')

    if check_origin:
        if domain_1.protein.unique_ID != domain_2.protein.unique_ID:
            raise exceptions.DomainException(f'Examining overlap of {domain_1!s} and {domain_2!s} but these are from different proteins')


    if len(domain_1) < len(domain_2):
        d_short = domain_1
        d_long = domain_2
    else:
        d_short = domain_2
        d_long = domain_1

    
    # ......OOOOOOOOOOOOOOOOOOOOOOO............       long
    #...XXXXXXXXXXXX?????                             short
    #
    if d_short.start < d_long.start:
        if d_short.end < d_long.start:
            return 0.0
        else:
            return ((d_short.end - d_long.start)+1)/len(d_short)

    # ......OOOOOOOOOOOOOOOOOOOOOOO.............     end
    #.                   ?????XXXXXXXXXXXX......     short
    #
    if d_short.end > d_long.end:
        if d_short.start > d_long.end:
            return 0.0
        else:

            # note - the +1 accounts for the fact we're using 
            # an inclusive counting 
            return ((d_long.end - d_short.start)+1)/len(d_short)

    # if we get here d_short.start equal to or larger than d_long start
    # and d_short end equal to or smaller than d_long end, so 100% overlap
    return 1.0
    


## ------------------------------------------------------------------------
##
def domain_overlap_by_position(boundary_start1: int, boundary_end1: int, boundary_start2: int, boundary_end2: int) -> bool:
    """
    Given four sets of starting/ending positions, this function asks if 
    their boundaries overlap. 

    Parameters
    -----------
    boundary_start1 : int
        Position of domain 1 start

    boundary_end1 : int
        Position of domain 1 end

    boundary_start2 : int
        Position of domain 2 start

    boundary_end2 : int
        Position of domain 2 end

    Returns
    ----------
    boolean
        Returns true if the two domains overlap, else returns false
    """

    # note we do this swapping around which of the two domains passed as boundaries is 'a' and 'b' in 
    # the visual schematic below
    for x in [[boundary_start1, boundary_end1, boundary_start2, boundary_end2], [boundary_start2, boundary_end2,boundary_start1, boundary_end1]]:
        
        a_start = x[0]
        a_end   = x[1]
        b_start = x[2]
        b_end   = x[3]


        # scenario 1
        # AAAAAAAA
        #     BBBBBBBBB
        if a_start <= b_start and a_end >= b_start:
            return True

        # scenario 2
        #           AAAAAAAA
        #     BBBBBBBBB
        if a_start >= b_start and a_start <= b_end:
            return True

    return False
    



## ------------------------------------------------------------------------
##
def build_missing_domains(protein: Protein, new_domain_type: str = 'missing') -> list[dict[str, Any]]:
    """
    Function which takes a protein and builds a set of domains that represent 
    the "empty spaces". Domains are returned as a list of domain dictionaries
    which can be added to a protein via the add_domains() function.

    This tool is stateless - i.e. it does not alter the passed protein
    but instead only generates a numerical list which could be added as 
    a track.

    One could always combine this directly with the add_domains() function
    into a single line - e.g.
    
    # this line will automatically add all the missing regions as 
    # 'missing' proteins to the domain
    protein.add_domains(build_missing_domains(protein))

    Parameters
    -----------
    protein : shephard.protein.Protein object
        Protein object over which sites are identified

    new_domain_type : str (default = 'missing')
        Name to assign to the 'empty' domains.

    Returns
    -------------
    list of domain dictionaries

        Returns a list of domain dictionaries which can be then parsed or
        added to a protein via the add_domains() function.
    
    """

    check_protein(protein, 'build_missing_domains()')

    ##
    ## NOTE -this function uses i0 indexing to keep things simple and then
    ## corrects at the end
    ##
    
    # first constrct an empty vector of 0s. We're going to build '1s' into
    # the positions in the sequence occupied by domains
    all_res = [0]*len(protein)

    # (type annotation only) d is used for a Domain in the loop below and
    # for a [start, end] pair in the final loop, so cannot have a single type
    d: Any

    # for each domain in the protein
    for d in protein.domains:

        # for each position in each domain (note this will overwrite
        # which is fine). NOTE that we cyle from d.start-1 to d.end because
        # start and end index from real-world positions, but range is a non
        # inclusive function (while the domain boundaries are inclusive). 
        for i in range(d.start-1, d.end):
            all_res[i] = 1
                
    # we are now left with an all_res list where the 0s represent regions
    # not assigned to any domain

    # if we start inside an empty domain set inside to true
    if all_res[0] == 0:
        start = 0
        inside=True

    # else set start to -1  and inside to false
    else:
        start = -1
        inside=False

    all_domains=[]

    # for each position in the sequence (starting at 1 because 
    # we already assessed 0 above. 
    for i in range(1,len(all_res)):

        # if we find ourselves in an empty space
        if all_res[i] == 0:
            if not inside:
                inside=True
                start = i
        # if we fine ourselves in a domain of some kind
        else:

            # if we were previously in an empty space
            if inside:
                inside = False

                # not here we're adding in i0 indexing
                all_domains.append([start, i-1])

    # if we ended and were inside when we ended then the last
    # empty domain spans to the final residue in the sequence
    if inside:
        all_domains.append([start,len(all_res)-1])

    new_domain_list =[]
    for d in all_domains:

        # note the +1 here is so we insert at residue positions
        # that correctly map to real-space positions (i.e.i1 indexing)

        # construct a domain dictionary 
        local_domain: dict[str, Any] = {}
        local_domain['start'] = d[0]+1
        local_domain['end'] = d[1]+1
        local_domain['domain_type'] = new_domain_type

        new_domain_list.append(local_domain)

    return new_domain_list
            
        

## ------------------------------------------------------------------------
##
def build_domains_from_track_values(proteome: Proteome,
                                    track_name: str,
                                    binerize_function: Callable[[list[float]], Sequence[int] | NDArray[Any]],
                                    domain_type: str,
                                    gap_closure: int = 3,
                                    minimum_region_size: int = 20,
                                    extend_ends: int | None = None,
                                    verbose: bool = True) -> dict[str, list[dict[str, Any]]]:

    
    """
    Function which takes a Proteome and builds a set of domains based on
    values tracks in each Protein in that Proteome. This effectively 
    allows you to discretize some continous variable into distinct local 
    domains, which can often facilitate specific types of analysis. This
    conversion is done using a custom-passed binerize function which 
    converts a normal track into a track of 0s and 1s. Residues that
    are assigned a value of 1 will be included in a domain assuming they
    fall within a contigous region of sufficient size, as defined by
    the parameters gap_closure and minimum_region_size, as discussed 
    below.

    This function operates on an entire Proteome-level, and is stateless
    (i.e. does not directly alter the passed proteome). Instead, the 
    function dictionary where keys are unique_IDs of proteins and values 
    is a list of one or more Domain dictioinaries (with a start, end,
    and domain_type key:value pair).

    The domains dictionary can be added to a proteome using the 
    si_domains.add_domains_from_dictionary(). As an example, as possible 
    workflow is as follows:

    >>> d = build_domains_from_track_values(proteome, 'cool_track', trackfx, 'cool_domain')
    >>> si_domains.add_domains_from_dictionary(proteome, d)
    
    Under the hood, the function works by cycling through each protein, 
    extracting the track, and converting into domains.
        
    If a protein has no residues or it lacks a given track, the protein is 
    skipped.
    
    Parameters
    -----------
    proteome : shephard.proteome.Proteome
        The Proteome which is going to be scanned for each track. Note that
        the underlying Proteome is not altered by this function

    track_name : string
        Name of the track to convert. If the track name does not exist in
        a given protein that protein is skipped. In this way, a Proteome
        where only a subset of Proteins have tracks can be parsed without
        issue. The track must be a values track - symbols tracks should be
        converted to a values track first to avoid issue.

    binerize_function : function
        A function which takes a track and converts it to 0 or 1 (binerize, 
        as in, make binary). This enables a complex and continous 
        track to be converted into a binary classification, which is 
        practically what a domain-assigment needs (yes/no inside domain).
        This function must take in a single variable (the track values) 
        and return a new list or numpy array that is the same length as 
        the track values but possesses only 0 and 1 in each element.

    domain_type : str
        String that defines the name of the new domains to create. Can in
        principle be anything.

    gap_closure : int (default = 3)
        Defines the largest gap (a stretch of 0s) that will be filled in 
        (set to 1s) to generate contigous stretches of 1s. Specifically, for
        each gap size g from 1 to gap_closure, any window of g residues that
        is flanked on both sides by g 1s is filled (note this is whatever 
        the window holds, so for larger values of g it can fill a window 
        that is not all 0s). This helps avoid a 
        scenario where breaks in contigous stretches impede the definition 
        of a domain above a certain size, as defined by 
        minimum_region_size. In general a value of 3 works reasonably well 
        in most scenarios. Must be a non-negative integer (0 means no gaps 
        are closed).

    minimum_region_size : int (default = 20)
        Defines the smallest size for a domain allowed (i.e. regions with 
        at least minimum_region_size residues are kept). This can be varied
        depending on the question or data, and it may make sense to have 
        corresponding changes in gap_closure if this value becomes 
        substantially larger than a gap_closure of 3. Must be a 
        non-negative integer.

    extend_ends : int (default = None)
        This is a somewhat niche feature which, if set to a number, means 
        that we check the value immediately inside the first (and last) 
        extend_ends residues of the binarized track (i.e. the value at 
        position extend_ends + 1, counting in from each terminus), and if 
        it is 1 set the extend_ends values between it and the terminus 
        to 1. If extend_ends is as long as the protein (or longer), half 
        the protein length is used instead. This is provided because sometimes
        binerize functions will inherently struggle with the very ends of 
        sequences, so this provides a way to cast the first and last 
        extend_ends values to be 1. This is fairly specific and probably
        only worth using in a scenario where there is a clear issue

    verbose : bool (default = True)
        This flag enables the function to print statues every 500 proteins.
        If the binerize function is expensive this can be good to ensure 
        progress is proceeding.

    Returns
    -------------
    dict
        Returns a dictionary of key-value pairs, where each key is a unique
        ID and each value is a list of 1 or more domain dictionaries. This
        return dictionary can be directly added to a Proteome using the 
        si_domains.add_domains_from_dictionary() function.

    Raises
    -------------
    DomainException
        If the parameters are invalid, if the named track is a symbols 
        track, or if the binerize function does not return a list/array of
        0s and 1s the same length as the protein.

    """

    # validate the numerical parameters up front
    for (pname, pval) in [('gap_closure', gap_closure), ('minimum_region_size', minimum_region_size)]:
        if isinstance(pval, bool) or not isinstance(pval, (int, np.integer)) or pval < 0:
            raise exceptions.DomainException(f'{pname} must be a non-negative integer, but got [{pval!r}]')

    if extend_ends is not None:
        if isinstance(extend_ends, bool) or not isinstance(extend_ends, (int, np.integer)) or extend_ends < 0:
            raise exceptions.DomainException(f'extend_ends must be None or a non-negative integer, but got [{extend_ends!r}]')
    
    check_proteome(proteome, 'build_domains_from_track_values()')

    if not callable(binerize_function):
        raise exceptions.DomainException(f'binerize_function must be a function, but got an object of type [{type(binerize_function).__name__}]')

    # the domain dictionaries this function returns are no use if the type
    # is one a Domain cannot have
    if domain_type is None or len(str(domain_type).strip()) == 0:
        raise exceptions.DomainException('domain_type cannot be None or an empty string')

    new_domains = {}

    c = 0
    for protein in proteome:

        # a protein with no residues cannot have a domain. Note this used to
        # skip any protein shorter than 3*gap_closure + 1 residues, to keep 
        # the gap-closing windows inside the sequence. That is not needed (a
        # window that runs off the end of the sequence can never be filled),
        # and meant short proteins were silently dropped even when they 
        # held a region of at least minimum_region_size residues
        if len(protein) == 0:
            continue
        
        # this is the counter of proteins we've actually scanned - if
        # we hit a 500-protein milestone print status if verbose is true
        c = c + 1
        if verbose and c % 500 == 0:
            print(f'On {int(c)} of {len(proteome)}')
        
        # safe = false so will return None if no track of that name
        # found, and if so we continue to next protein. Note t is annotated
        # as Any because it is a Track here and the Track's values below
        t: Any = protein.track(track_name, safe=False)
        if t is None:
            continue

        # this only makes sense for a values track
        if t.track_type != 'values':
            raise exceptions.DomainException(f'Track [{track_name}] in protein [{protein.unique_ID}] is a symbols track, but build_domains_from_track_values() requires a values track')

        # extract out the values
        t = t.values
        
        # and apply the binerize function to the values
        B = binerize_function(t)

        # add to help debugging, and convert B to a list of ints so the code 
        # below behaves the same whether a list or numpy array (of ints, 
        # floats or bools) was returned
        #
        # Note the values are checked BEFORE they are cast to int. int() 
        # truncates, so checking afterwards let any value between 0 and 2 
        # through (e.g. a function that returned the raw 0-1 scores, rather
        # than thresholding them, had every score below 1 read as 0)
        try:
            B = list(B)
            is_binary = all(x == 0 or x == 1 for x in B)
        except (TypeError, ValueError):
            raise exceptions.DomainException(f'Binerize function must return a list or array of 0s and 1s, but returned an object of type [{type(B).__name__}] for protein [{protein.unique_ID}]') from None

        if len(B) != len(protein):
            raise exceptions.DomainException('Binerize function failed to return an array or list that matches the protein sequence length')

        if not is_binary:
            raise exceptions.DomainException(f'Binerize function must return only 0s and 1s, but returned other values for protein [{protein.unique_ID}]')

        B = [int(x) for x in B]
            

        ## Part 1 - remove gapes
        for g in range(1, gap_closure+1):
            # first fill in 


            # for each position
            i = 0
            finished = False
            while not finished:

                p1 = i
                p2 = i + g
                p3 = i + 2*g
                p4 = i + 3*g

                # if the complete set of smaller regions ahead is empty or 
                # fully assigned skip ahead because nothing to do here...
                if np.sum(B[p1:p4]) == 0:
                    i = p4

                elif np.sum(B[p1:p4]) == 3*g:

                    # we jump to the p3 position (and NOT p4) as this allows us to skip along without
                    # discarding positions we need for filling. Note if we know everything is empty
                    # it doesn't matter and we can jump to p4
                    i = p3

                else:
                    # if we have gapsize number of hits
                    if np.sum(B[p1:p2])  == g:

                        # and if a gap away there is another gapsize 
                        if general_utilities.numerical_sum(B[p3:p4])  == g:                        
                            B[p2:p3] = [1]*g
                    
                    i = i + 1

                # note '>' rather than '>=' - the final window (which ends
                # exactly at the C-terminus) must still be examined, otherwise
                # a gap next to the C-terminus is never closed while the 
                # equivalent gap at the N-terminus is
                if i + 3*g > len(B):
                    finished = True


        ## Part 2 - remove regions that are too small (i.e. shorter than 
        # minimum_region_size). Note we do this with a simple run-length pass;
        # this previously used str.replace(), which skips overlapping matches
        # (so with gap_closure=0 only every other short region was removed), 
        # and also removed regions of exactly minimum_region_size residues, 
        # despite this being documented as the smallest size allowed
        idx = 0
        n_res = len(B)
        while idx < n_res:
            if B[idx] == 1:
                run_start = idx
                while idx < n_res and B[idx] == 1:
                    idx = idx + 1

                if idx - run_start < minimum_region_size:
                    for j in range(run_start, idx):
                        B[j] = 0
            else:
                idx = idx + 1

        ## Part 3 - extend ends if required
        if extend_ends:
                
            # note we don't check length of extend ends initially, so if they're too big for the sequence
            # dynamicaly resize them so they're 1/2 of the sequence length. Note integer division here
            # because this value is used as an index
            if extend_ends + 1 >= len(B):
                extend_ends_val = len(B)//2
            else:
                extend_ends_val = extend_ends

            # if the resizing above (or a passed value of 0) leaves us with nothing to extend
            # there is nothing to do here
            if extend_ends_val > 0:

                # if the residue immediately inside the N-terminal window is assigned, extend the
                # assignment out to the N-terminus
                if B[extend_ends_val] == 1:
                    B[0:extend_ends_val] = [1]*extend_ends_val

                # ... and symmetrically at the C-terminus
                if B[-(extend_ends_val + 1)] == 1:
                    B[-extend_ends_val:] = [1]*extend_ends_val
            
        ## Part 4 - extract domain boundaires
        local_domains=[]
        if B[0] == 1:
            inside = True
            start = 0
        else:
            inside = False
            
        # for each position
        for idx in range(0,len(B)):

            i = B[idx]
                
            if i == 1:
                if inside:
                    continue
                else:
                    inside = True
                    start = idx

            if i == 0:
                if inside:
                    inside = False
                    end = idx-1
                    local_domains.append({'start':start+1,'end':end+1,'domain_type':domain_type})

        # if we finished inside
        if inside:
            local_domains.append({'start':start+1,'end':len(B),'domain_type':domain_type})

        # if we found any local domains...
        if len(local_domains) > 0:
            new_domains[protein.unique_ID] = local_domains

    return new_domains


   
# used for test example - kept in case we want to expand or update this in          

# def calculate_domain_length(domain):
#    """
#    Function that returns a domain's length
#    
#    Parameters
#    -------------
#    domain : Domain
#    Domain object in question
#
#    Returns
#    ------------
#    int
#    Returns the length of the domain
#    """
#    
#    return len(domain)


                
            


