"""ATLANTIDA (ocean tide loading) and PROLET (tidal prediction after ETERNA).

Functions with the parameters of the command `pyprolet`:
    pyprolet.atlantida(...)  -> LoadResult    ocean loading, PROLET.GRW
    pyprolet.prolet(...)     -> TideResult    prediction from PROLET.GRW
    pyprolet.predict(...)    -> PredictResult both
Classes of the previous interface: Atlantida, Prolet.
"""
from pyprolet.config import AtlantidaConfig
from pyprolet.core import Atlantida, Prolet, ProletError, data_dir
from pyprolet.api import (LoadResult, PredictResult, TideResult, atlantida, predict,
                          prolet)

__all__ = ["atlantida", "prolet", "predict", "AtlantidaConfig", "LoadResult", "TideResult",
           "PredictResult", "ProletError", "Atlantida", "Prolet", "data_dir"]
