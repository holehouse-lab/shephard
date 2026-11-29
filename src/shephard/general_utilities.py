"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Callable, Collection, Iterable, Sequence
from typing import Any, SupportsInt, TypeVar, cast

from shephard.exceptions import UtilitiesException

STANDARD_AAs = 'ACDEFGHIKLMNPQRSTVWY'

# a line in a SHEPHARD file that starts with this character is a comment, and
# is skipped by every reader
SHEPHARD_FILE_COMMENT_CHARACTER = '#'

# the type cast_or_none() casts to (e.g. float when cast_type is float)
_CastType = TypeVar('_CastType')


## ------------------------------------------------------------------------
##
def valid_keyword(keywordname: str, kw: object, kwlist: Sequence[object]) -> None:
    """
    Function that checks a keyword argument is one of an allowed set of
    options, raising an exception if not.

    Parameters
    ------------
    keywordname : str
        Name of the argument being checked (used in the error message).

    kw : unknown
        Value passed for the argument.

    kwlist : list
        List of allowed values.

    Returns
    -------
    None
        No return value, but raises a UtilitiesException if kw is not in
        kwlist.

    """
    if kw not in kwlist:
        raise UtilitiesException(f"Provided keyword '{kw}' for argument {keywordname} but expected one of {kwlist!s}")


## ------------------------------------------------------------------------
##
def cast_or_none(value: Any, cast_type: Callable[[Any], _CastType], exception: type[Exception] = UtilitiesException) -> _CastType | None:
    """
    Function that takes a value and a type (cast_type). If the value is None
    the fuction returns None. Otherwise the the cast_type will try and cast 
    the value. 
    
    Parameters
    ------------
    value : unknown
        Some kind of variable that can (hopefully) be cast to cast_type.
    
    cast_type : some type of castable type
        A Python type that could be used to cast a variable, such as str, int,
        float etc.

    exception : Exception subclass (default = UtilitiesException)
        Exception raised if the cast fails, which lets the caller raise the
        exception appropriate to the object being built (e.g. a 
        SiteException).

    Returns
    -------
    None or casted type
        None if value is None, otherwise the cast value.

    """

    if value is None:
        return None
    else:
    
        # envelope this in a try/except block to help the user out
        try:
            return cast_type(value)
        except Exception as e:
            raise exception(f'Unable to cast [{value!r}] to {getattr(cast_type, "__name__", cast_type)}, error below:\n{e!s}')


## ------------------------------------------------------------------------
##
def cast_position(position: object, exception: type[Exception] = UtilitiesException, name: str = 'position') -> int:
    """
    Function that validates a sequence position (or any other integer
    index, such as a domain start/end) and returns it as a Python int.

    Integers (including numpy integers), floats that are exactly integers
    (e.g. 5.0 or np.float64(5.0)), and strings that parse as integers
    (e.g. '5') are all accepted. Everything else - including floats with a
    fractional part (which were previously silently truncated), NaN,
    booleans and None - raises the passed exception.

    Parameters
    ------------
    position : unknown
        The value to be validated.

    exception : Exception subclass (default = UtilitiesException)
        Exception raised if the value is not a valid integer position.

    name : str (default = 'position')
        Name of the value (used in the error message).

    Returns
    -------
    int
        The position as a Python int. Note this function does NOT check the
        position falls inside a protein.

    """

    # bool is a subclass of int, but True/False is never a meaningful position
    if isinstance(position, bool):
        raise exception(f'{name} must be an integer, but got a boolean [{position!r}]')

    if isinstance(position, numbers.Integral):
        return int(position)

    if isinstance(position, numbers.Real):

        # converting a huge non-float Real (e.g. a Fraction) to a float 
        # overflows
        try:
            is_integer = math.isfinite(position) and float(position).is_integer()
        except OverflowError:
            is_integer = False

        if is_integer:
            # the cast is for the type checker only: numbers.Real does not
            # declare __int__, so int() is not known to accept one, although
            # it does (floats, numpy floats and Fractions all convert)
            return int(cast(SupportsInt, position))
        raise exception(f'{name} must be an integer, but got [{position!r}]')

    if isinstance(position, str):

        # note int() accepts underscores between digits ('1_0' is 10), which
        # is Python syntax and not something that belongs in a position
        if '_' not in position:
            try:
                return int(position.strip())
            except ValueError:
                pass

    raise exception(f'{name} must be an integer, but got [{position!r}]')


## ------------------------------------------------------------------------
##
def is_hashable(value: object) -> bool:
    """
    Function that returns True if the passed value can be used as a 
    dictionary key. Names (of attributes, Tracks, Domains etc.) are used as
    dictionary keys throughout SHEPHARD, so this lets a name that could 
    never be a key (e.g. a list) be dealt with as a name that was not 
    found, rather than raising a TypeError.

    Parameters
    ------------
    value : unknown
        The value to be tested.

    Returns
    -------
    bool
        True if the value is hashable, False if not.

    """

    try:
        hash(value)
    except TypeError:
        return False

    return True


## ------------------------------------------------------------------------
##
def check_name_can_be_written(name: object, exception: type[Exception], description: str) -> None:
    """
    Function that checks a name (a unique_ID or an attribute name) will be the
    same name after it has been written to a SHEPHARD file and read back in.

    The SHEPHARD file readers strip the whitespace from around every field, 
    and ignore empty fields. A name that is empty, or that starts or ends 
    with whitespace, therefore cannot be read back: it either comes back as 
    a different name or makes the line unreadable. Rather than finding this
    out when a file is read we refuse such a name when it is assigned.

    Names are written with str(), so a name that is not a string is checked 
    as the string it would be written as.

    Parameters
    ------------
    name : unknown
        The name to be checked.

    exception : Exception class
        The exception raised if the name cannot be written.

    description : str
        What the name is (e.g. 'A protein unique_ID'). Used to start the 
        error message.

    Returns
    -------
    None
        No return value, but raises the passed exception if the name could 
        not be written and read back.

    """

    name_as_written = str(name)

    if len(name_as_written.strip()) == 0:
        raise exception(f'{description} cannot be an empty string, as it could not be written to (and read back from) a SHEPHARD file')

    if name_as_written != name_as_written.strip():
        raise exception(f'{description} cannot start or end with whitespace, as it would not be the same when written to (and read back from) a SHEPHARD file, but got [{name!r}]')


## ------------------------------------------------------------------------
##
def check_unique_ID_can_be_written(unique_ID: object, exception: type[Exception]) -> None:
    """
    Function that checks a protein unique_ID will be the same unique_ID after
    it has been written to a SHEPHARD file and read back in.

    As well as the requirements on every name (see check_name_can_be_written())
    a unique_ID is the first field on the line in every SHEPHARD file, so one
    that starts with the comment character turns its line into a comment, 
    and everything on that line is silently lost when the file is read.

    Parameters
    ------------
    unique_ID : unknown
        The unique_ID to be checked.

    exception : Exception class
        The exception raised if the unique_ID cannot be written.

    Returns
    -------
    None
        No return value, but raises the passed exception if the unique_ID 
        could not be written and read back.

    """

    check_name_can_be_written(unique_ID, exception, 'A protein unique_ID')

    if str(unique_ID).startswith(SHEPHARD_FILE_COMMENT_CHARACTER):
        raise exception(f"A protein unique_ID cannot start with '{SHEPHARD_FILE_COMMENT_CHARACTER}', as SHEPHARD files treat lines that start with '{SHEPHARD_FILE_COMMENT_CHARACTER}' as comments, but got [{unique_ID!r}]")


## ------------------------------------------------------------------------
##
def check_attribute_names_can_be_written(attributes: dict[Any, Any] | None, exception: type[Exception]) -> None:
    """
    Function that checks every name in an attributes dictionary will be the 
    same name after it has been written to a SHEPHARD file and read back in
    (see check_name_can_be_written()).

    Parameters
    ------------
    attributes : dict or None
        The attributes dictionary to be checked, where keys are attribute 
        names. None (no attributes) is allowed.

    exception : Exception class
        The exception raised if a name cannot be written.

    Returns
    -------
    None
        No return value, but raises the passed exception if any attribute
        name could not be written and read back.

    """

    if attributes is None:
        return None

    for name in attributes:
        check_name_can_be_written(name, exception, 'An attribute name')

    return None


## ------------------------------------------------------------------------
##
def string_to_list_of_strings(inval: str | list[str] | tuple[str, ...] | set[str]) -> list[str]:
    """
    Function that converts a string, or a list/tuple/set of strings, into a
    list of unique strings (preserving the order in which they first 
    appear).

    Parameters
    ------------
    inval : str or list/tuple/set of str
        One or more strings.

    Returns
    -------
    list of str
        A list of strings with no duplicates.

    """

    if isinstance(inval, str):
        return [inval]

    elif isinstance(inval, (list, tuple, set)):

        for i in inval:
            if not isinstance(i, str):
                raise UtilitiesException(f'Expected either a single string or a list of strings, but the list contained [{i!r}]')

        # remove duplicates (while preserving order) so the same annotation
        # is never returned twice
        return list(dict.fromkeys(inval))

    else:
        raise UtilitiesException('Expected either a single string or a list of strings')



## ------------------------------------------------------------------------
##
def numerical_average(l: Collection[float]) -> float:
    """
    Simple function that returns the mean of a list or any iterable
    data type

    Parameters:
    ----------------
    l : list, np.ndarray, or any intertable container type that can be
        iterated over

    Returns:
    ----------------
    float
        Returns the average obtained by summing all elements and 
        dividing by number of elements


    """
    if len(l) == 0:
        raise UtilitiesException('Cannot compute the average of an empty collection')

    return numerical_sum(l)/len(l)


## ------------------------------------------------------------------------
##
def numerical_sum(l: Iterable[float]) -> float:
    """
    Simple function that returns the sum of a list or any iterable
    data type

    Parameters:
    ----------------
    l : list, np.ndarray, or any intertable container type that can be
        iterated over

    Returns:
    ----------------
    numerical
        Returns a value that reflects the sum of the elements, where type
        will be dictated by the Python rules for numerical addition .

    """


    t: float = 0

    for i in l:
        t = t + i

    return t

## ------------------------------------------------------------------------
##
def variable_is_dictionary(v: object, exc: type[Exception], msg: str, or_none: bool = False) -> None:
    """
    General function to verify if a variable is a dictionary.

    Parameters
    -----------
    v : proposed dictionary
        Variable we are check if is a dictionary or not

    exc : Exception
        Subclass of exception that will be raised upon failured

    msg : str
        String to be passed to the exception when it's raised

    or_none : bool
        Variable that if is true returns True if 'v' is dict or None
        Otherwise only returns True if V is a dict

    Returns
    -------
    None or exception-rasied
        If the passed variable is a dictionary returns None, else
        raises an exception

    """

    if or_none:
        if v is None:
            return None

    if not isinstance(v, dict):
        raise exc(msg)

    return None



