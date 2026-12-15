#!/usr/bin/env python3
"""The same comparison as check.py, through the Python modules.

Usage (the directory with atlantida*.so and mprolet*.so in PYTHONPATH):
    PYTHONPATH=build python tests/regression/check_python.py [--only CASE ...]

atlantida.compute(..., emulate_original_bugs=True) must reproduce
reference/<case>/PROLET.GRW and mprolet.routines.prolet the RESULTS.DAT.
"""
import argparse
import os
import sys
import tempfile
from pathlib import Path

import atlantida
import mprolet

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import CASES  # noqa: E402
from make_reference import strip_timestamp  # noqa: E402

DATA = HERE.parent.parent / "pyprolet" / "data"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--only", nargs="*")
    a = p.parse_args()
    failed = 0
    cwd = os.getcwd()
    for c in CASES:
        if a.only and c["name"] not in a.only:
            continue
        ref = HERE / "reference" / c["name"]
        st = c["station"]
        y, m, d = c["date"]
        msgs = []
        with tempfile.TemporaryDirectory() as work:
            os.chdir(work)
            try:
                Path("atlantida.conf").write_text(c["conf"])
                res = atlantida.compute("atlantida.conf", f"{DATA}/", ".", st["name"], st["lat"],
                                        st["lon"], st["alt"], y, m, d, c["step"], c["days"],
                                        emulate_original_bugs=True)
                if Path("PROLET.GRW").read_text() != (ref / "PROLET.GRW").read_text():
                    msgs.append("PROLET.GRW differs")
                if (ref / "RESULTS.DAT").exists():
                    mprolet.routines.prolet(
                        "filini.ini", ["PROLET.GRW", "none", "none", "none"], st["name"],
                        st["lat"], st["lon"], st["alt"], [y, m, d, 0], c["days"], c["step"],
                        c["ocnout"], c["kod"], "PROLET.GRW", f"{DATA}/common/")
                    code, message = mprolet.routines.last_error()
                    if code:
                        msgs.append(f"prolet failed: {message.decode().strip()}")
                    else:
                        new = strip_timestamp(Path("RESULTS.DAT").read_text())
                        if new != (ref / "RESULTS.DAT").read_text():
                            msgs.append("RESULTS.DAT differs")
                        nres = mprolet.inout.date_time.shape[0]
                        if mprolet.inout.prdata.shape[0] != nres:
                            msgs.append("prdata/date_time size mismatch")
                waves = ", ".join(w["name"] for w in res["waves"])
            finally:
                os.chdir(cwd)
        print(f"{'OK  ' if not msgs else 'FAIL'} {c['name']:32s} {'; '.join(msgs)}  [{waves}]",
              flush=True)
        failed += bool(msgs)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
