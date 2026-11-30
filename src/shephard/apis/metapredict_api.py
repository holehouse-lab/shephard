##
## API into metapredict
##
## For all APIS we do do not make hard dependencies, safe informative
## import checking should be done.
##


from __future__ import annotations

import inspect
from typing import TYPE_CHECKING, Any

from shephard.exceptions import APIException, ProteinException
from shephard.interfaces import interface_tools

if TYPE_CHECKING:
    from shephard.proteome import Proteome

## Note we deliberately do NOT import metapredict (or run a prediction) here.
## Importing metapredict pulls in PyTorch, which takes several seconds, and
## because shephard.apis imports this module that cost was previously paid by
## anyone importing ANY of the APIs (e.g. just to read a FASTA file). Instead,
## metapredict is imported (and its version checked) the first time one of the
## API functions is actually called. 'meta' is set to None if metapredict is
## not installed.
_NOT_LOADED = object()
meta: Any = _NOT_LOADED


## ------------------------------------------------------------------------
##
def _check_metapredict() -> None:
    """
    Internal function that imports metapredict (if it has not been imported
    already) and ensures it is installed and is a version we can work with.
    Called at the top of every public function in this module.

    Returns
    -----------------
    None
        No return type, but raises an APIException if metapredict is missing
        or too old.

    """

    global meta

    if meta is _NOT_LOADED:
        try:
            import metapredict
            meta = metapredict
        except ModuleNotFoundError:
            meta = None

    if meta is None:
        raise APIException('Unable to import metapredict.\nTo use the metapredict API, make sure metapredict is installed. This can be done as follows:\n\npip install metapredict')

    # metapredict V3 introduced the version keyword, so its absence tells us we
    # are working with an older release
    if 'version' not in inspect.signature(meta.predict_disorder).parameters:
        raise APIException('SHEPHARD requires metapredict V3 or higher. Please upgrade:\n\npip install --upgrade metapredict')


## ------------------------------------------------------------------------
##
def _predict(proteome: Proteome, **kwargs: Any) -> tuple[dict[str, str], dict[str, Any]]:
    """
    Internal function that runs a batch metapredict prediction over every
    protein in the Proteome, re-raising any error from metapredict as an 
    APIException (so that ``except ShephardException`` catches it).

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome
        Proteome to predict over.

    **kwargs
        Passed to metapredict.predict_disorder()

    Returns
    -----------------
    tuple
        (uid2seq, predictions), where uid2seq maps unique_IDs to sequences
        and predictions is the dictionary returned by metapredict. Returns
        ({}, {}) for an empty Proteome.

    """

    interface_tools.check_proteome(proteome, 'metapredict_api')

    uid2seq = {}
    for p in proteome:
        uid2seq[p.unique_ID] = p.sequence

    # metapredict raises on an empty input, so there is nothing to do here
    if len(uid2seq) == 0:
        return (uid2seq, {})

    try:
        D = meta.predict_disorder(uid2seq, **kwargs)
    except Exception as e:
        raise APIException(f'metapredict failed to predict disorder ({type(e).__name__}: {e})') from e

    return (uid2seq, D)


## ------------------------------------------------------------------------
##
def _check_names(names: dict[str, str]) -> None:
    """
    INTERNAL FUNCTION (not for public API use)

    Checks the Track and Domain names passed to one of the annotation 
    functions are usable, BEFORE anything is predicted or added. A missing 
    or empty name is otherwise only found when the first Track or Domain 
    is added, which is after the (slow) prediction and can be part-way 
    through annotating the Proteome.

    Parameters
    -----------------
    names : dict
        Dictionary mapping the name of each argument to the value passed 
        for it.

    Returns
    -----------------
    None
        No return type, but raises an APIException if any name is None or 
        an empty (or whitespace-only) string.

    """

    for (argument, value) in names.items():
        if value is None or len(str(value).strip()) == 0:
            raise APIException(f'{argument} cannot be None or an empty string; nothing has been added')


## ------------------------------------------------------------------------
##
def _check_for_clashes(proteome: Proteome, uid2domains: dict[str, list[tuple[int, int, str]]], track_name: str | None) -> None:
    """
    Internal function that checks - BEFORE anything is added - that none of 
    the Domains or Tracks about to be added already exist, so that with 
    safe=True a clash raises an exception without leaving the Proteome 
    half-annotated.

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome
        Proteome being annotated.

    uid2domains : dict
        Dictionary mapping unique_IDs to a list of (start, end, domain_type)
        tuples that are about to be added.

    track_name : str or None
        Name of the Track about to be added to every protein (or None if no
        Track is being added).

    Returns
    -----------------
    None
        No return value, but raises a ProteinException on a clash (the same
        exception Protein.add_track()/add_domain() would raise).

    """

    for unique_ID in uid2domains:
        protein = proteome.protein(unique_ID)

        if track_name is not None and track_name in protein.track_names:
            raise ProteinException(f'Protein [{unique_ID}] already has a Track named [{track_name}]; nothing has been added. Use safe=False to overwrite existing Tracks')

        for (start, end, domain_type) in uid2domains[unique_ID]:
            if protein.domain(f'{domain_type}_{start}_{end}', safe=False) is not None:
                raise ProteinException(f'Protein [{unique_ID}] already has a [{domain_type}] domain at {start}-{end}; nothing has been added. Use safe=False to overwrite existing Domains')


## ------------------------------------------------------------------------
##
def _planned_domains(D: dict[str, Any], uid2seq: dict[str, str], name: str, annotate_folded_domains: bool, folded_domain_name: str) -> dict[str, list[tuple[int, int, str]]]:
    """
    Internal function that converts metapredict's (0-indexed, half-open)
    domain boundaries into the (1-indexed, inclusive) Domains that will be
    added to each protein.

    Returns
    -----------------
    dict
        Dictionary mapping unique_IDs to a list of (start, end, domain_type)
        tuples.

    """
    planned = {}
    for k in uid2seq:
        X = D[k]
        planned[k] = [(b[0]+1, b[1], name) for b in X.disordered_domain_boundaries]
        if annotate_folded_domains:
            planned[k].extend([(b[0]+1, b[1], folded_domain_name) for b in X.folded_domain_boundaries])
    return planned


## ------------------------------------------------------------------------
##
def annotate_proteome_with_disorder_track(proteome: Proteome,
                                          name: str = 'disorder',
                                          device: int | str | None = None,
                                          version: int = 3,
                                          show_progress_bar: bool = True,
                                          safe: bool = True) -> None:

    """
    Function that annotates a proteome with disorder Tracks 
    for every protein. 

    By default, disorder Tracks are named 'disorder', although
    this can be changed by setting the `name` parameter.

    Disorder prediction uses the batch mode in metapredict, which
    leverages parallel predictions automatically on GPUs or CPUs.
    However, if a specific device is requested, this can be passed

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome
        Proteome object to be annotated.

    name : str
        Name of the Track added to each Protein.
        Default = 'disorder'

    device : int or str 
        Identifier for the device to be used for predictions. 
        Possible inputs: 'cpu', 'mps', 'cuda', or an int that corresponds to
        the index of a specific cuda-enabled GPU. If 'cuda' is specified and
        cuda.is_available() returns False, instead of falling back to CPU, 
        metapredict will raise an Exception so you know that you are not
        using CUDA as you were expecting. 
        The default is None, which means we check if there is a
        cuda-enabled GPU and, if there is, try to use it. If an int is
        passed we use cuda:<int> as the device, where the GPU numbering is
        0-indexed (so 0 corresponds to the first GPU). Only set this if you
        know which GPU you want to use. Note that MPS is only supported in
        PyTorch 2.1 or later, and is still fairly new, so use it at your own
        risk.
                                          
    version : int
        Defines the metapredict version to use (must be one of 1, 2 
        or 3).

    show_progress_bar : bool
        Flag which, if set to True, means a progress bar is printed as 
        predictions are made, while if False no progress bar is printed.
        Default  =  True

    safe : bool
        Flag which, if set to False, means the function overwrites 
        existing Tracks with the same name if present. If True, an 
        existing Track with the same name triggers an exception, which is
        raised BEFORE any Tracks are added.
        Default = True.
        
    Returns
    -----------------
    None
        No return type, but the Protein objects in the Proteome 
        will be annotated with per-residue disorder Tracks.

    """
    _check_metapredict()
    _check_names({'name': name})

    (uid2seq, D) = _predict(proteome, device=device, show_progress_bar=show_progress_bar, version=version)

    if safe:
        _check_for_clashes(proteome, {k: [] for k in uid2seq}, name)

    for k in uid2seq:
        proteome.protein(k).add_track(name, values=D[k][1], safe=safe)

    

## ------------------------------------------------------------------------
##
def annotate_proteome_with_disordered_domains(proteome: Proteome,
                                              name: str = 'IDR',
                                              disorder_threshold: float | None = None,
                                              annotate_folded_domains: bool = False,
                                              folded_domain_name: str = 'FD',
                                              device: int | str | None = None,
                                              version: int = 3,
                                              show_progress_bar: bool = True,
                                              safe: bool = True) -> None:
    """
    Function that annotates a proteome with disordered
    Domains (IDRs) for every protein. 

    By default, disordered Domains are named as 'IDR's, although
    this can be changed by setting the `name` parameter.

    In addition, if requested, folded domains can also be annotated
    as those domains which are not IDRs. These folded domains are
    named 'FD's by default, although this can be changed by setting
    the `folded_domain_name` parameter.
    
    Disorder prediction uses the batch mode in metapredict, which 
    leverages parallel predictions automatically on GPUs or CPUs.
    However, if a specific device is requested this can be passed

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome 
        Proteome object to be annotated.

    name : str
        Name to give IDR domains.

    disorder_threshold : float
        Threshold to be used to define IDRs by the metapredict
        domain decomposition algorithm. If set to None (default)
        metapredict uses the threshold appropriate for the version
        being used, which is what we strongly recommend.

    annotate_folded_domains : bool
        Flag which, if included, means we ALSO annotate 
        the regions that are not IDRs as 'FD' (folded
        domains), where the name can be changed using
        the folded_domain_name variable.
        Default = False
    
    folded_domain_name : str
        String used to name Folded Domains. Only relevant
        if annotate_folded_domains is set to True.
        Default = 'FD'

    device : int or str 
        Identifier for the device to be used for predictions. 
        Possible inputs: 'cpu', 'mps', 'cuda', or an int that corresponds to
        the index of a specific cuda-enabled GPU. If 'cuda' is specified and
        cuda.is_available() returns False, instead of falling back to CPU, 
        metapredict will raise an Exception so you know that you are not
        using CUDA as you were expecting. 
        The default is None, which means we check if there is a
        cuda-enabled GPU and, if there is, try to use it. If an int is
        passed we use cuda:<int> as the device, where the GPU numbering is
        0-indexed (so 0 corresponds to the first GPU). Only set this if you
        know which GPU you want to use. Note that MPS is only supported in
        PyTorch 2.1 or later, and is still fairly new, so use it at your own
        risk.

    version : int
        Defines the metapredict version to use (must be one of 1, 2 
        or 3).

    show_progress_bar : bool
        Flag which, if set to True, means a progress bar is printed as 
        predictions are made, while if False no progress bar is printed.
        Default  =  True

    safe : bool
        If True (default), trying to add a Domain that already exists (i.e.
        a Domain of the same type with exactly the same start and end) 
        triggers an exception, which is raised BEFORE any Domains are 
        added. If False, such a Domain is over-written. Note that other 
        pre-existing Domains (e.g. IDRs from an earlier run with a 
        different disorder_threshold) are NOT removed, so to re-annotate 
        a Proteome you should first remove the old Domains.
        
    Returns
    -----------------
    None
        No return type, but the Protein objects in the Proteome 
        will be annotated with disordered Domain annotations.
        
    """
    
    _check_metapredict()

    if annotate_folded_domains:
        _check_names({'name': name, 'folded_domain_name': folded_domain_name})
    else:
        _check_names({'name': name})

    (uid2seq, D) = _predict(proteome, device=device, show_progress_bar=show_progress_bar, version=version, return_domains=True, disorder_threshold=disorder_threshold)

    planned = _planned_domains(D, uid2seq, name, annotate_folded_domains, folded_domain_name)

    if safe:
        _check_for_clashes(proteome, planned, None)

    for k in planned:
        for (start, end, domain_type) in planned[k]:
            proteome.protein(k).add_domain(start, end, domain_type, safe=safe)



## ------------------------------------------------------------------------
##
def annotate_proteome_with_disorder_tracks_and_disordered_domains(proteome: Proteome,
                                                                  track_name: str = 'disorder',
                                                                  domain_name: str = 'IDR',
                                                                  disorder_threshold: float | None = None,
                                                                  annotate_folded_domains: bool = False,
                                                                  folded_domain_name: str = 'FD',
                                                                  device: int | str | None = None,
                                                                  version: int = 3,
                                                                  show_progress_bar: bool = True,
                                                                  safe: bool = True) -> None:
    """
    Function that annotates a proteome with disorder Tracks and
    disorder Domains for every protein. 

    By default, disorder Tracks are named 'disorder', although
    this can be changed by setting the `track_name` parameter.

    By default, disordered Domains are named as 'IDR's, although
    this can be changed by setting the `domain_name` parameter.

    In addition, if requested, folded domains can also be annotated
    as those domains which are not IDRs. These folded domains are
    named 'FD's by default, although this can be changed by setting
    the `folded_domain_name` parameter.

    Disorder prediction uses the batch mode in metapredict, which 
    leverages parallel predictions automatically on GPUs or CPUs.
    However, if a specific device is requested this can be passed

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome 
        Proteome object to be annotated.

    track_name : str
        Name of the Track added to each Protein. 
        Default = 'disorder'

    domain_name : str
        Name of the Domain added to each Protein. 
        Default = 'IDR'

    disorder_threshold : float
        Threshold to be used to define IDRs by the metapredict
        domain decomposition algorithm. If set to None (default)
        metapredict uses the threshold appropriate for the version
        being used, which is what we strongly recommend.

    annotate_folded_domains : bool
        Flag which, if included, means we ALSO annotate 
        the regions that are not IDRs as 'FD' (folded
        domains), where the name can be changed using
        the folded_domain_name variable.
        Default = False

    folded_domain_name : str
        String used to name Folded Domains. Only relevant
        if annotate_folded_domains is set to True.
        Default = 'FD'

    device : int or str 
        Identifier for the device to be used for predictions. 
        Possible inputs: 'cpu', 'mps', 'cuda', or an int that corresponds to
        the index of a specific cuda-enabled GPU. If 'cuda' is specified and
        cuda.is_available() returns False, instead of falling back to CPU, 
        metapredict will raise an Exception so you know that you are not
        using CUDA as you were expecting. 
        The default is None, which means we check if there is a
        cuda-enabled GPU and, if there is, try to use it. If an int is
        passed we use cuda:<int> as the device, where the GPU numbering is
        0-indexed (so 0 corresponds to the first GPU). Only set this if you
        know which GPU you want to use. Note that MPS is only supported in
        PyTorch 2.1 or later, and is still fairly new, so use it at your own
        risk.           

    version : int
        Defines the metapredict version to use (must be one of 1, 2 
        or 3).

    show_progress_bar : bool
        Flag which, if set to True, means a progress bar is printed as 
        predictions are made, while if False no progress bar is printed.
        Default  =  True

    safe : bool
        If True (default), trying to add a Track that already exists, or a
        Domain that already exists (i.e. a Domain of the same type with 
        exactly the same start and end), triggers an exception, which is 
        raised BEFORE anything is added. If False, such Tracks and Domains
        are over-written. Note that other pre-existing Domains (e.g. IDRs 
        from an earlier run with a different disorder_threshold) are NOT 
        removed, so to re-annotate a Proteome you should first remove the
        old Domains.
        
    Returns
    -----------------
    None
        No return type, but the Protein objects in the Proteome 
        will be annotated with per-residue disorder Tracks and
        disordered Domain annotations.

    """
    
    _check_metapredict()

    if annotate_folded_domains:
        _check_names({'track_name': track_name, 'domain_name': domain_name, 'folded_domain_name': folded_domain_name})
    else:
        _check_names({'track_name': track_name, 'domain_name': domain_name})

    # batch predict disorder annotations/scores
    (uid2seq, D) = _predict(proteome, device=device, show_progress_bar=show_progress_bar, version=version, return_domains=True, disorder_threshold=disorder_threshold)

    planned = _planned_domains(D, uid2seq, domain_name, annotate_folded_domains, folded_domain_name)

    if safe:
        _check_for_clashes(proteome, planned, track_name)

    # for each unique ID
    for k in uid2seq:

        for (start, end, domain_type) in planned[k]:
            proteome.protein(k).add_domain(start, end, domain_type, safe=safe)

        proteome.protein(k).add_track(track_name, values=D[k].disorder, safe=safe)

