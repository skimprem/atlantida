#!/usr/bin/env python3
"""The same comparison as check.py, through the functions of pyprolet.

Usage (the directory with atlantida*.so and mprolet*.so and the repository
root in PYTHONPATH):
    PYTHONPATH=build:. python tests/regression/check_api.py [--only CASE ...]

For every case:
  * pyprolet.atlantida(<atlantida.conf of the case>) and
    pyprolet.atlantida(AtlantidaConfig.read(<the same file>)), i.e. with the
    configuration written again by AtlantidaConfig, must reproduce
    reference/<case>/PROLET.GRW (emulate_original_bugs=True);
  * pyprolet.prolet(reference GRW) must reproduce reference/<case>/RESULTS.DAT.
"""
import argparse
import sys
import tempfile
from pathlib import Path

import pyprolet
from pyprolet import AtlantidaConfig

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import CASES  # noqa: E402
from make_reference import strip_timestamp  # noqa: E402

DATA = HERE.parent.parent / "pyprolet" / "data"


def check_case(c, work: Path) -> list[str]:
    ref = HERE / "reference" / c["name"]
    st = c["station"]
    station = dict(latitude=st["lat"], longitude=st["lon"], height=st["alt"],
                   station=st["name"])
    period = dict(start=c["date"], days=c["days"], step=c["step"])
    msgs = []
    conf = work / "atlantida.conf"
    conf.write_text(c["conf"])
    old = (ref / "PROLET.GRW").read_text()
    for label, config in (("file", conf), ("AtlantidaConfig", AtlantidaConfig.read(conf))):
        out = work / label
        pyprolet.atlantida(config, **station, **period, output=out, data=DATA,
                           emulate_original_bugs=True)
        if (out / "PROLET.GRW").read_text() != old:
            msgs.append(f"PROLET.GRW differs ({label})")
    if (ref / "RESULTS.DAT").exists():
        out = work / "prolet"
        out.mkdir()
        (out / "PROLET.GRW").write_text(old)
        tide = pyprolet.prolet(out / "PROLET.GRW", **station, **period,
                               component=str(c["kod"]), ocean=c["ocnout"] == "Y",
                               output=out, data=DATA)
        if strip_timestamp((out / "RESULTS.DAT").read_text()) != (ref / "RESULTS.DAT").read_text():
            msgs.append("RESULTS.DAT differs")
        if len(tide.data) == 0:
            msgs.append("empty prediction")
    return msgs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--only", nargs="*")
    a = p.parse_args()
    failed = 0
    for c in CASES:
        if a.only and c["name"] not in a.only:
            continue
        with tempfile.TemporaryDirectory() as work:
            try:
                msgs = check_case(c, Path(work))
            except Exception as e:  # noqa: BLE001
                msgs = [f"{type(e).__name__}: {e}"]
        print(f"{'OK  ' if not msgs else 'FAIL'} {c['name']:32s} {'; '.join(msgs)}", flush=True)
        failed += bool(msgs)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
