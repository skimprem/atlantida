"""Functions of pyprolet: the same parameters as the command `pyprolet`.

    import pyprolet

    load = pyprolet.atlantida(latitude=55.7, longitude=36.758, height=194,
                              station="zven", output="out")
    load.waves                     # DataFrame: wave, species, component, amplitude, phase

    tide = pyprolet.prolet("out/PROLET.GRW", latitude=55.7, longitude=36.758,
                           height=194, start="2013-06-29", days=2, step=60,
                           output="out")
    tide.data                      # DataFrame: time, total, body, ocean

    res = pyprolet.predict(latitude=55.7, longitude=36.758, height=194,
                           start="2013-06-29 00", days=2, output="out")
    res.load.waves, res.tide.data

Errors: ValueError (invalid parameters), atlantida.Error (ATLANTIDA),
pyprolet.ProletError (PROLET).
"""
from __future__ import annotations

import datetime as dt
import os
import tempfile
import threading
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

import atlantida as _atlantida
import mprolet

from .config import AtlantidaConfig
from .core import check_prolet, data_dir, fortran_names, fortran_text

__all__ = ["atlantida", "prolet", "predict", "LoadResult", "TideResult", "PredictResult",
           "parse_start", "PROLET_COMPONENTS"]

# PROLET components (code KOD): name -> code
PROLET_COMPONENTS = {"G": 0, "2": 2, "3": 3, "4": 4, "5": 5, "6": 6, "7": 7, "8": 8, "9": 9}

# PROLET writes its files to the current directory, which is changed for the
# call: one call at a time
_prolet_lock = threading.Lock()


@dataclass
class LoadResult:
    """Result of atlantida()."""

    waves: pd.DataFrame                      # wave, species, component, amplitude, phase
    grids: dict[str, pd.DataFrame]           # wave -> latitude, longitude, amplitude, phase
    files: list[Path]
    config: AtlantidaConfig | None = None    # None if a config file was used unchanged

    @property
    def grw(self) -> Path | None:
        """PROLET.GRW, if written."""
        return next((f for f in self.files if f.name == "PROLET.GRW"), None)


@dataclass
class TideResult:
    """Result of prolet()."""

    data: pd.DataFrame                       # time, total[, body, ocean]
    files: list[Path] = field(default_factory=list)


@dataclass
class PredictResult:
    """Result of predict()."""

    load: LoadResult
    tide: TideResult


# --------------------------------------------------------------------- helpers
def parse_start(value) -> tuple[int, int, int, int]:
    """Start moment -> (year, month, day, hour).

    Accepts datetime/date, (year, month, day[, hour]) or a string
    'YYYY-MM-DD', 'YYYY-MM-DD HH', 'YYYY-MM-DDTHH[:00]'.  PROLET starts at a
    whole hour."""
    if isinstance(value, dt.datetime):
        if value.minute or value.second or value.microsecond:
            raise ValueError("the start must be a whole hour")
        return value.year, value.month, value.day, value.hour
    if isinstance(value, dt.date):
        return value.year, value.month, value.day, 0
    if isinstance(value, (tuple, list)):
        if len(value) not in (3, 4):
            raise ValueError("start: (year, month, day[, hour])")
        y, m, d, *h = (int(x) for x in value)
        dt.datetime(y, m, d, h[0] if h else 0)          # validation
        return y, m, d, h[0] if h else 0
    text = str(value).strip().replace("T", " ")
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d %H", "%Y-%m-%d"):
        try:
            return parse_start(dt.datetime.strptime(text, fmt))
        except ValueError as e:
            if "whole hour" in str(e):
                raise
    raise ValueError(f"invalid start {value!r} (YYYY-MM-DD[ HH])")


def _check_period(days, step):
    days = float(days)
    step = float(step)
    if not 0 < days <= 9800:
        raise ValueError("days: 0 < DAYS <= 9800")
    if step <= 0 or step != int(step):
        raise ValueError("step: a whole number of minutes > 0")
    step = int(step)
    if (step <= 1440 and 1440 % step) or (step > 1440 and step % 1440):
        raise ValueError("step: a divisor of 1440 minutes (1, 2, 5, 10, 15, 30, 60, ...) "
                         "or a multiple of 1440")
    if step > days * 1440:
        raise ValueError("step is longer than the period")
    return days, step


def _height(height):
    if not -9000 <= float(height) <= 9000:
        raise ValueError("height: -9000..9000 m")


def _coordinates(latitude, longitude):
    if latitude is None or longitude is None:
        raise ValueError("latitude and longitude are required")
    if not -90 <= float(latitude) <= 90:
        raise ValueError("latitude: -90..90 degrees")
    if not -180 <= float(longitude) <= 180:
        raise ValueError("longitude: -180..180 degrees (east positive)")


def _data(data) -> Path:
    path = Path(data) if data else Path(data_dir())
    if not path.is_dir():
        raise ValueError(f"data directory not found: {path}")
    return path


def _prolet_component(component) -> int:
    comp = str(component).strip().upper()
    if comp == "0":
        comp = "G"
    if comp not in PROLET_COMPONENTS:
        raise ValueError(f"PROLET component {component!r}: G (gravity), 2..9")
    return PROLET_COMPONENTS[comp]


def _in(directory: Path, name) -> Path:
    path = Path(name)
    return path if path.is_absolute() or path.parent != Path(".") else directory / path


def _waves_frame(result) -> pd.DataFrame:
    rows = [(w["name"], w["species"], c["name"], c["amplitude"], c["phase"])
            for w in result["waves"] for c in w["components"]]
    return pd.DataFrame(rows, columns=["wave", "species", "component", "amplitude", "phase"])


def _grids(result) -> dict[str, pd.DataFrame]:
    return {g["wave"]: pd.DataFrame(g["nodes"],
                                    columns=["latitude", "longitude", "amplitude", "phase"])
            for g in result["grids"]}


# ------------------------------------------------------------------- functions
def atlantida(config=None, *, latitude, longitude, height=0, station="station",
              start=None, days=1.0, step=60, output=".", data=None, threads=0,
              verbose=False, emulate_original_bugs=False, **parameters) -> LoadResult:
    """Ocean tide loading at the station (ATLANTIDA).

    config      path of atlantida.conf, AtlantidaConfig or None (defaults);
    parameters  changes of the configuration (AtlantidaConfig fields: waves,
                ocean_model, earth_model, component, phases, dissipation,
                mass_correction, lat_dep, groups, ocean_load, grid, band);
    height      m (ATLANTIDA uses whole metres: rounded);
    start, days, step  the period (start: see parse_start; ATLANTIDA checks it
                only);
    output      directory for PROLET.GRW, OCEAN_LOAD.txt, GRID_<wave>.txt.
    """
    _coordinates(latitude, longitude)
    _height(height)
    days, step = _check_period(days, step)
    y, m, d, _ = parse_start(start) if start is not None else (2000, 1, 1, 0)
    data = _data(data)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    parameters = {k: v for k, v in parameters.items() if v is not None}

    with tempfile.TemporaryDirectory(prefix="pyprolet-") as tmp:
        if isinstance(config, (str, os.PathLike)) and not parameters:
            cfg, path = None, Path(config)
            if not path.is_file():
                raise ValueError(f"configuration file not found: {path}")
        else:
            if isinstance(config, AtlantidaConfig):
                cfg = config
            elif config is None:
                cfg = AtlantidaConfig()
            else:
                cfg = AtlantidaConfig.read(config)
            cfg = cfg.replace(**parameters)
            path = cfg.write(Path(tmp) / "atlantida.conf")
        res = _atlantida.compute(str(path), f"{data}/", str(output), str(station),
                                 latitude, longitude, int(round(float(height))), y, m, d,
                                 float(step), float(days), threads=int(threads),
                                 verbose=bool(verbose),
                                 emulate_original_bugs=bool(emulate_original_bugs))
    return LoadResult(waves=_waves_frame(res), grids=_grids(res),
                      files=[_in(output, f) for f in res["files"]], config=cfg)


def prolet(grw, *, latitude, longitude, height=0.0, start, days=1.0, step=60,
           component="G", ocean=True, station="station", output=".",
           data=None) -> TideResult:
    """Tidal prediction (PROLET, after ETERNA) from PROLET.GRW.

    component   G (gravity, nm/s^2), 2 vertical, 3 SN, 4 EW displacement (mm),
                5 SN, 6 EW tilt (nrad), 7 8 9 strain (nanostrain);
    ocean       with the ocean loading (PROLET.GRW must contain it);
    start       datetime, date, (y, m, d[, h]) or 'YYYY-MM-DD[ HH]';
    output      directory for RESULTS.DAT and RESULTS.PRN.
    """
    _coordinates(latitude, longitude)
    _height(height)
    days, step = _check_period(days, step)
    initim = list(parse_start(start))
    kod = _prolet_component(component)
    grw = Path(grw).resolve()
    if not grw.is_file():
        raise ValueError(f"file not found: {grw}")
    common = _data(data).absolute() / "common"
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    ocnout = "Y" if ocean else "N"

    with _prolet_lock:
        cwd = os.getcwd()
        os.chdir(output)
        try:
            mprolet.routines.prolet("",  # filini: not used
                                    fortran_names([grw.name, "none", "none", "none"]),
                                    fortran_text(station), float(latitude), float(longitude),
                                    float(height), initim, days, float(step), ocnout, kod,
                                    fortran_text(grw, path=True),
                                    fortran_text(f"{common}/", path=True))
            check_prolet()
            data_ = mprolet.inout.prdata.copy()
            times = mprolet.inout.date_time.copy()
        finally:
            os.chdir(cwd)

    names = ["total", "body", "ocean"][: data_.shape[1]]
    df = pd.DataFrame(data_, columns=names)
    df.insert(0, "time", [dt.datetime(*map(int, row)) for row in times])
    return TideResult(data=df, files=[output / "RESULTS.DAT", output / "RESULTS.PRN"])


def predict(config=None, *, latitude, longitude, height=0.0, station="station", start,
            days=1.0, step=60, ocean=True, output=".", data=None, threads=0,
            verbose=False, **parameters) -> PredictResult:
    """ATLANTIDA and PROLET: the ocean loading and the tidal prediction.

    The parameters are those of atlantida() and prolet(); the PROLET
    component is the ATLANTIDA one (G or 2..9; not T).  ocean=False: the
    prediction without the ocean loading (the loading is still computed).
    """
    parameters = {k: v for k, v in parameters.items() if v is not None}
    load = atlantida(config, latitude=latitude, longitude=longitude, height=height,
                     station=station, start=start, days=days, step=step, output=output,
                     data=data, threads=threads, verbose=verbose, **parameters)
    cfg = load.config or AtlantidaConfig.read(config)
    if not cfg.groups or load.grw is None:
        raise ValueError("predict needs the wave groups (groups=True) in PROLET.GRW")
    if ocean and not cfg.ocean_load:
        raise ValueError("ocean=True needs the ocean loading (ocean_load=True)")
    tide = prolet(load.grw, latitude=latitude, longitude=longitude, height=height,
                  start=start, days=days, step=step, component=cfg.component,
                  ocean=ocean, station=station, output=output, data=data)
    return PredictResult(load=load, tide=tide)
