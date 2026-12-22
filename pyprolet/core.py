"""Python interface of ATLANTIDA + PROLET.

    from pyprolet import Atlantida, Prolet

    # ocean loading and delta-factors -> PROLET.GRW (+ OCEAN_LOAD.txt)
    res = Atlantida().compute("atlantida.conf", station="zven", latitude=55.7,
                              longitude=36.758, altitude=194, output=".")

    # tidal prediction from PROLET.GRW -> pandas.DataFrame
    p = Prolet()
    p.proc("filini.ini", ["PROLET.GRW", "none", "none", "none"], "zven", 55.7,
           36.758, 194, [2013, 6, 29, 0], 2.0, 1.0, "Y", 0, "PROLET.GRW")
    df = p.result()

The data files (pyprolet/data) are installed with the package; another data
directory can be given with ``data=``.
"""
import datetime as dt
import os
from importlib import resources
from pathlib import Path

import pandas as pd

import atlantida as _atlantida
import mprolet

__all__ = ["Atlantida", "Prolet", "ProletError", "data_dir"]


class ProletError(RuntimeError):
    """Error of PROLET (invalid parameters, missing or damaged file).

    ``code``: 1 - invalid data or parameters, 2 - file not found or not
    writable, 3 - read error or unexpected end of file, 4 - not implemented.
    """

    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def fortran_text(text, path=False) -> bytes:
    """A string for a CHARACTER argument of mprolet: f2py itself accepts only
    ASCII str.  Fortran opens files with the ANSI functions on Windows, so a
    path must be representable in the code page of the system there."""
    if isinstance(text, bytes):
        return text
    text = str(text)
    if os.name != "nt":
        return os.fsencode(text)
    try:
        return text.encode("mbcs", "strict" if path else "replace")
    except UnicodeEncodeError:
        raise ValueError("PROLET cannot open this path (characters outside the Windows "
                         f"code page): {text}") from None


def fortran_names(names):
    """File names for the argument FILNAM (CHARACTER(48) array) of
    mprolet.routines.prolet, padded with blanks: f2py pads with NUL bytes,
    which then appear in RESULTS.PRN."""
    return [fortran_text(n)[:48].ljust(48) for n in names]


def check_prolet():
    """Raises ProletError if the last call of mprolet.routines.prolet failed."""
    code, message = mprolet.routines.last_error()
    if code:
        if isinstance(message, (bytes, bytearray)):
            message = message.decode("mbcs" if os.name == "nt" else "utf-8", "replace")
        raise ProletError(int(code), str(message).strip())


def data_dir() -> str:
    """Directory of the data installed with the package (with a trailing /)."""
    return str(resources.files("pyprolet") / "data") + "/"


class Atlantida:
    """Ocean tide loading at a station and the wave groups of PROLET.GRW."""

    def __init__(self, data=None):
        self.data = data or data_dir()

    def compute(self, config, station="", latitude=0.0, longitude=0.0, altitude=0,
                year=2000, month=1, day=1, step=60.0, days=1.0, output=".",
                threads=0, verbose=False):
        """Runs atlantida; returns a dict (see atlantida.compute)."""
        Path(output).mkdir(parents=True, exist_ok=True)
        return _atlantida.compute(str(config), self.data, str(output), station, latitude,
                                  longitude, altitude, year, month, day, step, days,
                                  threads=threads, verbose=verbose)

    @staticmethod
    def waves_frame(result):
        """The ocean loading of compute() as a DataFrame (wave, component, ...)."""
        rows = [dict(wave=w["name"], species=w["species"], **c)
                for w in result["waves"] for c in w["components"]]
        return pd.DataFrame(rows, columns=["wave", "species", "name", "amplitude", "phase"])


class Prolet:
    """Tidal prediction (PROLET, after ETERNA) from a PROLET.GRW file."""

    def __init__(self, data=None):
        self.common = (data or data_dir()) + "common/"
        self.ocnout = "Y"

    def proc(self, filini, filnam, station_name, latitude, longitude, height, initim,
             dlit, step, ocnout, kod, grw):
        """Runs prolet (arguments as mprolet.routines.prolet); files RESULTS.DAT
        and RESULTS.PRN are written to the current directory.  `filini` is
        not used (PROLET.INI of the original); filnam[1:] are not used.

        Raises ProletError on errors (an incomplete RESULTS.DAT is deleted)."""
        self.ocnout = ocnout
        mprolet.routines.prolet(fortran_text(filini), fortran_names(filnam),
                                fortran_text(station_name), latitude, longitude, height,
                                initim, dlit, step, ocnout, kod, fortran_text(grw, path=True),
                                fortran_text(self.common, path=True))
        check_prolet()
        return True

    def result(self):
        """The prediction of the last proc() call as a DataFrame.

        Columns: date_time, tide (total), and with ocnout = 'Y' also
        'tide+body' (the body tide; name kept for compatibility) and 'ocean'.
        """
        t = mprolet.inout.date_time
        times = [dt.datetime(*map(int, row)) for row in t]
        data = mprolet.inout.prdata
        names = ["tide", "tide+body", "ocean"][: data.shape[1]]
        df = pd.DataFrame(data.copy(), columns=names)
        df.insert(0, "date_time", times)
        return df
