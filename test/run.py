"""Example: the same as run.sh through the Python modules.

Build/install first (pip install . , or meson) so that the modules
atlantida and mprolet and the package pyprolet can be imported.
"""
from pathlib import Path

from pyprolet import Atlantida, Prolet

here = Path(__file__).resolve().parent
data = str(here.parent / "pyprolet" / "data") + "/"

station, latitude, longitude, altitude = "zven", 55.700, 36.758, 194
year, month, day, step, days = 2013, 6, 29, 1.0, 2.0

res = Atlantida(data).compute(here / "atlantida.conf", station, latitude, longitude,
                              altitude, year, month, day, step, days, output=".")
print(Atlantida.waves_frame(res))

p = Prolet(data)
p.proc("filini.ini", ["PROLET.GRW", "none", "none", "none"], station, latitude, longitude,
       altitude, [year, month, day, 0], days, step, "Y", 0, "PROLET.GRW")
print(p.result())
