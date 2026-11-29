##
## API into ALBATROSS
##
## For all APIS we do do not make hard dependencies, safe informative
## import checking should be done.
##


from __future__ import annotations

from typing import TYPE_CHECKING, Any

from shephard.exceptions import APIException, ProteinException, DomainException
from shephard.interfaces import interface_tools

if TYPE_CHECKING:
    from shephard.proteome import Proteome

## Note sparrow (the package in which ALBATROSS is implemented) is NOT imported
## here. Importing sparrow pulls in PyTorch, which is slow, so it is imported
## the first time one of the functions here is actually called; importing this
## module is therefore always fast and safe. batch_predict is set to None if
## sparrow is not installed.
_NOT_LOADED = object()
batch_predict: Any = _NOT_LOADED


## ------------------------------------------------------------------------
##
def _check_sparrow() -> None:
    """
    Internal function that imports sparrow (if it has not been imported 
    already) and ensures it is installed. Called at the top of every public
    function in this module.

    Returns
    -----------------
    None
        No return type, but raises an APIException if sparrow is missing.

    """

    global batch_predict

    if batch_predict is _NOT_LOADED:
        # sparrow renamed the batch_predict module to batch_predictor (the old
        # name is deprecated and will be removed), so we try the new name 
        # first and fall back to the old one for older versions of sparrow
        try:
            from sparrow.predictors.batch_predictor import batch_predict as _batch_predict
            batch_predict = _batch_predict
        except ModuleNotFoundError:
            try:
                from sparrow.predictors.batch_predict import batch_predict as _batch_predict
                batch_predict = _batch_predict
            except ModuleNotFoundError:
                batch_predict = None

    if batch_predict is None:
        raise APIException('Unable to import sparrow (the package where ALBATROSS is implemented).\nTo use ALBATROSS, make sure sparrow is installed. This can be done as follows:\n\npip install git+https://git@github.com/idptools/sparrow.git')


## ------------------------------------------------------------------------
##
def _check_attribute_names(rg_name: str, re_name: str) -> None:
    """
    INTERNAL FUNCTION (not for public API use)

    Checks the two attribute names are different. If they are the same the
    end-to-end distance would be written over the radius of gyration (with
    safe=False), or every protein would be given the radius of gyration 
    before the end-to-end distance then failed to be added (with safe=True).

    Parameters
    -----------------
    rg_name : str
        Name of the attribute the radius of gyration is stored under.

    re_name : str
        Name of the attribute the end-to-end distance is stored under.

    Returns
    -----------------
    None
        No return type, but raises an APIException if the names match.

    """

    if rg_name == re_name:
        raise APIException(f'rg_name and re_name must be different, but both are [{rg_name}]; nothing has been added')


## ------------------------------------------------------------------------
##
def _predict_dimensions(uid2seq: dict[str, str], gpuid: int, show_progress_bar: bool) -> tuple[dict[str, Any], dict[str, Any]]:
    """
    Internal function that predicts rg and re for every sequence in uid2seq,
    re-raising any error from sparrow as an APIException.

    Parameters
    -----------------
    uid2seq : dict
        Dictionary mapping keys to sequences.

    gpuid : int
        GPU identifier passed to sparrow.

    show_progress_bar : bool
        Passed to sparrow.

    Returns
    -----------------
    tuple
        (rg, re) prediction dictionaries (both empty if uid2seq is empty).

    """

    if len(uid2seq) == 0:
        return ({}, {})

    try:
        rg = batch_predict(uid2seq, network='scaled_rg', gpuid=gpuid, show_progress_bar=show_progress_bar)
        re = batch_predict(uid2seq, network='scaled_re', gpuid=gpuid, show_progress_bar=show_progress_bar)
    except Exception as e:
        raise APIException(f'ALBATROSS (sparrow) failed to predict dimensions ({type(e).__name__}: {e})') from e

    return (rg, re)

    
## ------------------------------------------------------------------------
##
def annotate_proteome_with_dimensions(proteome: Proteome,
                                      rg_name: str = 'rg',
                                      re_name: str = 're',
                                      gpuid: int = 00,
                                      show_progress_bar: bool = True,
                                      batch_mode: None = None,
                                      safe: bool = True) -> None:
    """
    Function that annotates a proteome with it's predicted radius
    of gyration (rg) and end-to-end distance (re) for every protein.

    By default, rg and re are added as attributes to each Protein, with
    the names 'rg' and 're' respectively. However, this can be changed
    by setting the `rg_name` and `re_name` parameters.

    Dimension prediction uses the batch mode in sparrow, which
    leverages parallel predictions automatically on GPUs or CPUs.
    However, if a specific device is requested, this can be passed via
    the `gpuid` parameter.

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome 
        Proteome object to be annotated.

    rg_name : str
        Name of the rg attribute added to each Protein.

    re_name : str
        Name of the re attribute added to each Protein.

    gpuid : int 
        Identifier for the GPU being requested. Note that if
        this is left unset the code will use the first GPU available
        and if none is available will default back to CPU; in 
        general, it is recommended not to try and set this unless
        there's a specific reason why a specific GPU should be
        used. Default = 0.

    show_progress_bar : bool
        Flag which, if set to True, means a progress bar is printed as 
        predictions are made, while if False no progress bar is printed.
        Default  =  True

    batch_mode : None
        Deprecated and ignored - sparrow always uses batch mode here. Retained
        so existing code that passes this keyword continues to work.

    safe : bool
        Flag which, if set to False, means the function overwrites 
        existing rg/re attributes if present. If True, an existing 
        attribute triggers an exception, which is raised BEFORE any 
        attributes are added.
        Default = True.
        
    Returns
    -----------------
    None
        No return type, but the Protein objects in the Proteome 
        will be annotated with rg and re attributes.

    """

    _check_sparrow()
    interface_tools.check_proteome(proteome, 'annotate_proteome_with_dimensions (albatross_api)')
    _check_attribute_names(rg_name, re_name)

    uid2seq = {}
    for p in proteome:
        uid2seq[p.unique_ID] = p.sequence

    # check for clashes BEFORE adding anything, so a clash does not leave the
    # Proteome half-annotated
    if safe:
        for p in proteome:
            for n in (rg_name, re_name):
                if n in p.attributes:
                    raise ProteinException(f'Protein [{p.unique_ID}] already has an attribute named [{n}]; nothing has been added. Use safe=False to overwrite existing attributes')

    # batch predict dimensions for all proteins
    (rg, re) = _predict_dimensions(uid2seq, gpuid, show_progress_bar)

    # add as an attribute to the proteins
    for k in rg:
        proteome.protein(k).add_attribute(rg_name, rg[k][1], safe=safe)
        
    for k in re:
        proteome.protein(k).add_attribute(re_name, re[k][1], safe=safe)


        
## ------------------------------------------------------------------------
##
def annotate_domains_with_dimensions(proteome: Proteome,
                                     domain_type: str,
                                     rg_name: str = 'rg',
                                     re_name: str = 're',
                                     gpuid: int = 00,
                                     show_progress_bar: bool = True,
                                     batch_mode: None = None,
                                     safe: bool = True) -> None:
    """
    Function that annotates every domain matching the domain_name in
    a proteome with it's predicted radius of gyration (rg) and end-to-end
    distance (re).

    By default, rg and re are added as attributes to each Domain, with
    the names 'rg' and 're' respectively. However, this can be changed
    by setting the `rg_name` and `re_name` parameters.

    Dimension prediction uses the batch mode in sparrow, which
    leverages parallel predictions automatically on GPUs or CPUs.
    However, if a specific device is requested, this can be passed via
    the `gpuid` parameter.

    Parameters
    -----------------
    proteome : shephard.proteome.Proteome 
        Proteome object to be annotated.

    domain_type : str
        Type of the domain to be annotated.

    rg_name : str
        Name of the rg attribute added to each Domain.

    re_name : str
        Name of the re attribute added to each Domain.

    gpuid : int 
        Identifier for the GPU being requested. Note that if
        this is left unset the code will use the first GPU available
        and if none is available will default back to CPU; in 
        general, it is recommended not to try and set this unless
        there's a specific reason why a specific GPU should be
        used. Default = 0.

    show_progress_bar : bool
        Flag which, if set to True, means a progress bar is printed as 
        predictions are made, while if False no progress bar is printed.
        Default  =  True

    batch_mode : None
        Deprecated and ignored - sparrow always uses batch mode here. Retained
        so existing code that passes this keyword continues to work.

    safe : bool
        Flag which, if set to False, means the function overwrites 
        existing rg/re attributes if present. If True, an existing 
        attribute triggers an exception, which is raised BEFORE any 
        attributes are added.
        Default = True.
        
    Returns
    -----------------
    None
        No return type, but every Domain of the requested type will be
        annotated with rg and re attributes.

    """

    _check_sparrow()
    interface_tools.check_proteome(proteome, 'annotate_domains_with_dimensions (albatross_api)')
    _check_attribute_names(rg_name, re_name)

    # build the dictionary of keys to sequences. Note we key on the position of the
    # domain in the list rather than on unique_ID + domain_name; domain names are
    # unique within a protein, but concatenating the two is ambiguous if a unique_ID
    # itself contains an underscore
    target_domains = [d for d in proteome.domains if d.domain_type == domain_type]

    uid2seq = {}
    for idx, d in enumerate(target_domains):
        uid2seq[str(idx)] = d.sequence

    # check for clashes BEFORE adding anything, so a clash does not leave the
    # Proteome half-annotated
    if safe:
        for d in target_domains:
            for n in (rg_name, re_name):
                if n in d.attributes:
                    raise DomainException(f'Domain [{d}] already has an attribute named [{n}]; nothing has been added. Use safe=False to overwrite existing attributes')

    # batch predict dimensions for all domains
    (rg, re) = _predict_dimensions(uid2seq, gpuid, show_progress_bar)

    for idx, d in enumerate(target_domains):
        d.add_attribute(rg_name, rg[str(idx)][1], safe=safe)
        d.add_attribute(re_name, re[str(idx)][1], safe=safe)
    
        
