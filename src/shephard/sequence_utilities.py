"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

from . import general_utilities
from .exceptions import UtilitiesException


def inside_region(boundary_start: int, boundary_end: int, position: int) -> bool:
    """
    Given a position, does the position fall inside the defined region, inclusive
    for both start and end positions
    """
    if position >= boundary_start and position <= boundary_end:
        return True
    else:
        return False



def update_from_realworld(vals: list[int], use_realworld_numbering: bool = True) -> list[int]:
    """
    Takes in a list of values and IF use_realworld_numbering is
    true will subtract 1 from each (i.e. moving from a 1-indexed
    numbering to a 0-indexed numbering).

    If use_realword is false then the same numbers are returned
    and no alterations are made.

    """

    if use_realworld_numbering:
        return_vals = []
        for i in vals:
            return_vals.append(i - 1)
        return return_vals

    else:
        return vals


def update_to_realworld(vals: list[int], use_realworld_numbering: bool = True) -> tuple[int, ...]:
    """
    Takes in a list of values and IF use_realworld_numbering is
    true will add 1 from each (i.e. moving from a 0-indexed
    numbering to a 1-indexed numbering).

    If use_realword is false then the same numbers are returned
    and no alterations are made.

    """

    if use_realworld_numbering:
        return_vals = []
        for i in vals:
            return_vals.append(i + 1)
        return tuple(return_vals)

    else:
        return tuple(vals)



def get_bounding_sites(position: int, offset: int, maxlen: int) -> tuple[int, int]:
    """
    Given a position, returns the start and end positions of a window of
    +/- offset residues around it, truncated so the window never extends
    beyond the sequence (i.e. outside 1 to maxlen).

    Parameters
    ------------
    position : int
        Position at the center of the window (assumed to be valid).

    offset : int
        Number of residues either side of the position. Must be a
        non-negative integer.

    maxlen : int
        Length of the sequence.

    Returns
    -------
    tuple of int
        (start, end) positions of the window, both inclusive.

    """

    # a negative offset would invert the window (start > end) and silently
    # return empty regions, so we catch this here
    offset = general_utilities.cast_position(offset, UtilitiesException, name='offset')
    if offset < 0:
        raise UtilitiesException(f'offset must be a non-negative integer, but got [{offset}]')

    # compute start/end of context according to the offset
    p1 = max(1, position - offset)
    p2 = min(maxlen, position + offset)
    return (p1,p2)

            
