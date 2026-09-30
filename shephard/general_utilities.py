"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""

import math
import numbers

from shephard.exceptions import UtilitiesException

STANDARD_AAs = 'ACDEFGHIKLMNPQRSTVWY'


## ------------------------------------------------------------------------
##
def valid_keyword(keywordname, kw, kwlist):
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
def cast_or_none(value, cast_type, exception=UtilitiesException):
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
def cast_position(position, exception=UtilitiesException, name='position'):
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
        if math.isfinite(position) and float(position).is_integer():
            return int(position)
        raise exception(f'{name} must be an integer, but got [{position!r}]')

    if isinstance(position, str):
        try:
            return int(position.strip())
        except ValueError:
            pass

    raise exception(f'{name} must be an integer, but got [{position!r}]')


## ------------------------------------------------------------------------
##
def string_to_list_of_strings(inval):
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
def numerical_average(l):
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
def numerical_sum(l):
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


    t = 0

    for i in l:
        t = t + i

    return t

## ------------------------------------------------------------------------
##
def variable_is_dictionary(v, exc, msg, or_none=False):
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

    if or_none is True:
        if v is None:
            return None

    if not isinstance(v, dict):
        raise exc(msg)

    return None



