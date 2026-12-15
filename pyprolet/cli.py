"""Command `pyprolet` (also `python -m pyprolet`).

    pyprolet atlantida --lat 55.7 --lon 36.758 --height 194 --output out
    pyprolet prolet out/PROLET.GRW --lat 55.7 --lon 36.758 --height 194 \\
             --start 2013-06-29 --days 2 --step 60 --output out
    pyprolet predict --lat 55.7 --lon 36.758 --height 194 --start 2013-06-29 \\
             --days 2 --output out --csv out/tide.csv

`pyprolet SUBCOMMAND --help` lists the options.  The options are the
parameters of the functions pyprolet.atlantida(), prolet(), predict().
"""
from __future__ import annotations

import argparse
import sys

from .config import COMPONENTS, EARTH_MODELS, OCEAN_MODELS, WAVES

DESCRIPTION = """\
ATLANTIDA: ocean tide loading at a station and the wave groups of PROLET.GRW;
PROLET: tidal prediction (after ETERNA) from PROLET.GRW."""

COMPONENT_HELP = ("G gravity (nm/s^2), T tilt SN and EW (atlantida only), 2 vertical, "
                  "3 SN, 4 EW displacement (mm), 5 SN, 6 EW tilt (nrad), 7 8 9 strain")


def _add_station(p, height_default=0.0):
    g = p.add_argument_group("station")
    # coordinates are kept as text: ATLANTIDA reads them as long double
    g.add_argument("--lat", "--latitude", dest="latitude", required=True, type=_number,
                   metavar="DEG", help="latitude, degrees")
    g.add_argument("--lon", "--longitude", dest="longitude", required=True, type=_number,
                   metavar="DEG", help="longitude, degrees (east)")
    g.add_argument("--height", type=float, default=height_default, metavar="M",
                   help="height, m (default %(default)s)")
    g.add_argument("--station", "--name", dest="station", default="station",
                   help="station name (default %(default)s)")


def _add_period(p, start_required):
    g = p.add_argument_group("period")
    g.add_argument("--start", required=start_required, metavar="YYYY-MM-DD[THH]",
                   help="start (a whole hour)" + ("" if start_required else
                                                  "; atlantida only checks it"))
    g.add_argument("--days", type=float, default=1.0, help="duration, days (default 1)")
    g.add_argument("--step", type=float, default=60, metavar="MIN",
                   help="step, minutes, a divisor of 1440 (default 60)")


def _add_common(p):
    p.add_argument("-o", "--output", default=".", metavar="DIR",
                   help="output directory (default: current)")
    p.add_argument("--data", metavar="DIR",
                   help="data directory (default: the data installed with pyprolet)")
    p.add_argument("-q", "--quiet", action="store_true", help="print nothing but errors")


def _add_atlantida(p, predict=False):
    g = p.add_argument_group("ATLANTIDA parameters (override the configuration file)")
    g.add_argument("-c", "--config", metavar="FILE",
                   help="atlantida.conf (default: built-in defaults, see docs/en/user-guide.md)")
    g.add_argument("--waves", type=_waves, metavar="W1,W2,...",
                   help="waves: " + ",".join(WAVES) + " or 'all'")
    g.add_argument("--ocean-model", choices=OCEAN_MODELS, help="ocean tide model")
    g.add_argument("--earth-model", choices=EARTH_MODELS, help="Earth model")
    comps = [c for c in COMPONENTS if c != "T"] if predict else list(COMPONENTS)
    g.add_argument("--component", type=str.upper, choices=comps, help=COMPONENT_HELP)
    g.add_argument("--phases", choices=["local", "greenwich"], help="phase reference")
    g.add_argument("--dissipation", action=argparse.BooleanOptionalAction, default=None,
                   help="Earth model with dissipation")
    g.add_argument("--mass-correction", action=argparse.BooleanOptionalAction, default=None,
                   help="mass conservation correction")
    g.add_argument("--lat-dep", action=argparse.BooleanOptionalAction, default=None,
                   help="latitude dependent delta-factors (G only)")
    if not predict:
        g.add_argument("--groups", action=argparse.BooleanOptionalAction, default=None,
                       help="wave groups with delta-factors in PROLET.GRW")
        g.add_argument("--ocean-load", action=argparse.BooleanOptionalAction, default=None,
                       help="ocean loading of the waves")
        g.add_argument("--grid", nargs=6, type=float,
                       metavar=("LAT1", "LAT2", "DLAT", "LON1", "LON2", "DLON"),
                       help="compute the loading on a grid (GRID_<wave>.txt)")
    g.add_argument("--band", nargs=2, type=float, metavar=("F1", "F2"),
                   help="frequency band of the wave groups, cycles/day")
    g.add_argument("--threads", type=int, default=0, help="threads (default: all cores)")
    g.add_argument("--load-csv", metavar="FILE", help="write the loading table to FILE")
    if not predict:
        g.add_argument("--emulate-original-bugs", action="store_true",
                       help="reproduce two bugs of the original (regression tests only)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pyprolet", description=DESCRIPTION,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")

    p = sub.add_parser("atlantida", help="ocean tide loading -> PROLET.GRW, OCEAN_LOAD.txt",
                       description="Ocean tide loading at the station (ATLANTIDA). Writes "
                       "PROLET.GRW and OCEAN_LOAD.txt (GRID_<wave>.txt for a grid) to the "
                       "output directory and prints the loading.")
    _add_station(p)
    _add_period(p, start_required=False)
    _add_atlantida(p)
    _add_common(p)

    p = sub.add_parser("prolet", help="tidal prediction from PROLET.GRW -> RESULTS.DAT",
                       description="Tidal prediction (PROLET, after ETERNA) from PROLET.GRW. "
                       "Writes RESULTS.DAT and RESULTS.PRN to the output directory.")
    p.add_argument("grw", metavar="PROLET.GRW", help="wave groups (written by atlantida)")
    _add_station(p)
    _add_period(p, start_required=True)
    g = p.add_argument_group("PROLET parameters")
    g.add_argument("--component", type=str.upper, default="G",
                   choices=[c for c in COMPONENTS if c != "T"],
                   help=COMPONENT_HELP.replace(", T tilt SN and EW (atlantida only)", "")
                   + "; must be that of PROLET.GRW (default G)")
    g.add_argument("--ocean", action=argparse.BooleanOptionalAction, default=True,
                   help="with the ocean loading (default: yes)")
    g.add_argument("--csv", metavar="FILE", help="write the prediction to FILE (CSV)")
    _add_common(p)

    p = sub.add_parser("predict", help="atlantida + prolet in one run",
                       description="ATLANTIDA and PROLET: the ocean loading at the station "
                       "and the tidal prediction. Writes PROLET.GRW, OCEAN_LOAD.txt, "
                       "RESULTS.DAT, RESULTS.PRN to the output directory.")
    _add_station(p)
    _add_period(p, start_required=True)
    _add_atlantida(p, predict=True)
    g = p.add_argument_group("PROLET parameters")
    g.add_argument("--ocean", action=argparse.BooleanOptionalAction, default=True,
                   help="prediction with the ocean loading (default: yes)")
    g.add_argument("--csv", metavar="FILE", help="write the prediction to FILE (CSV)")
    _add_common(p)
    return parser


def _number(text: str) -> str:
    try:
        float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a number: {text!r}") from None
    return text


def _waves(text: str):
    if text.strip().lower() == "all":
        return WAVES
    return tuple(w for w in text.replace(" ", ",").split(",") if w)


def _config_changes(a) -> dict:
    keys = ["waves", "ocean_model", "earth_model", "component", "phases", "dissipation",
            "mass_correction", "lat_dep", "groups", "ocean_load", "grid", "band"]
    return {k: getattr(a, k, None) for k in keys if getattr(a, k, None) is not None}


def _print_load(load, quiet):
    if quiet:
        return
    if not load.waves.empty:
        table = load.waves.drop(columns="species").to_string(
            index=False, float_format=lambda x: f"{x:.4f}")
        print(table)
    for wave, grid in load.grids.items():
        print(f"grid {wave}: {len(grid)} nodes")
    for f in load.files:
        print(f"written: {f}")


def _print_tide(tide, quiet):
    if quiet:
        return
    d = tide.data
    if len(d):
        print(f"prediction: {len(d)} points, {d['time'].iloc[0]} .. {d['time'].iloc[-1]}")
        cols = [c for c in ("total", "body", "ocean") if c in d]
        print(d[cols].describe().loc[["min", "max", "mean"]].to_string(
            float_format=lambda x: f"{x:.4f}"))
    for f in tide.files:
        print(f"written: {f}")


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    # imported here so that --help works without the compiled modules
    import atlantida as _atlantida
    from . import api
    from .core import ProletError

    try:
        if a.command == "atlantida":
            load = api.atlantida(a.config, latitude=a.latitude, longitude=a.longitude,
                                 height=a.height, station=a.station, start=a.start,
                                 days=a.days, step=a.step, output=a.output, data=a.data,
                                 threads=a.threads, verbose=False,
                                 emulate_original_bugs=a.emulate_original_bugs,
                                 **_config_changes(a))
            if a.load_csv:
                load.waves.to_csv(a.load_csv, index=False)
            _print_load(load, a.quiet)
        elif a.command == "prolet":
            tide = api.prolet(a.grw, latitude=a.latitude, longitude=a.longitude,
                              height=a.height, start=a.start, days=a.days, step=a.step,
                              component=a.component, ocean=a.ocean, station=a.station,
                              output=a.output, data=a.data)
            if a.csv:
                tide.data.to_csv(a.csv, index=False)
            _print_tide(tide, a.quiet)
        else:
            res = api.predict(a.config, latitude=a.latitude, longitude=a.longitude,
                              height=a.height, station=a.station, start=a.start,
                              days=a.days, step=a.step, ocean=a.ocean, output=a.output,
                              data=a.data, threads=a.threads, **_config_changes(a))
            if a.load_csv:
                res.load.waves.to_csv(a.load_csv, index=False)
            if a.csv:
                res.tide.data.to_csv(a.csv, index=False)
            _print_load(res.load, a.quiet)
            _print_tide(res.tide, a.quiet)
    except (ValueError, OSError, _atlantida.Error, ProletError) as e:
        print(f"pyprolet: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
