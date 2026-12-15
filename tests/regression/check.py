#!/usr/bin/env python3
"""Compare the refactored programs with the reference outputs of the originals.

Usage:
    python tests/regression/check.py --atlantida build/atlantida \
        [--prolet build/prolet] [--data pyprolet/data] [--only CASE ...]

For every case of cases.py the new ``atlantida`` is run and its PROLET.GRW is
compared byte for byte with ``reference/<case>/PROLET.GRW``; then (if
``--prolet`` is given and the case has a reference) ``prolet`` is run on that
file and RESULTS.DAT is compared with the reference (without the line with
the time of the run).  Exit status 0 means that everything is identical.
"""
import argparse
import concurrent.futures as cf
import difflib
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import CASES  # noqa: E402
from make_reference import strip_timestamp  # noqa: E402

ROOT = HERE.parent.parent


def diff(a: str, b: str, name: str) -> str:
    lines = difflib.unified_diff(a.splitlines(), b.splitlines(), "reference/" + name,
                                 "new/" + name, lineterm="", n=1)
    return "\n".join(list(lines)[:20])


def run_case(c, atlantida, prolet, data, threads, emulate):
    ref = HERE / "reference" / c["name"]
    msgs = []
    times = {}
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        (work / "atlantida.conf").write_text(c["conf"])
        st = c["station"]
        y, m, d = c["date"]
        args = [atlantida, "atlantida.conf", f"{data}/", "./", st["name"],
                str(st["lat"]), str(st["lon"]), str(st["alt"]),
                str(y), str(m), str(d), str(c["step"]), str(c["days"]),
                "--quiet", "--threads", str(threads)] + (["--emulate-original-bugs"] if emulate else [])
        t0 = time.perf_counter()
        r = subprocess.run(args, cwd=work, capture_output=True, text=True)
        times["atlantida"] = time.perf_counter() - t0
        if r.returncode:
            return c["name"], False, [f"atlantida failed: {r.stderr.strip()}"], times
        new = (work / "PROLET.GRW").read_text()
        old = (ref / "PROLET.GRW").read_text()
        if new != old:
            msgs.append("PROLET.GRW differs\n" + diff(old, new, "PROLET.GRW"))
        if prolet and (ref / "RESULTS.DAT").exists():
            # prolet always reads the reference GRW, so that its own check is
            # independent of atlantida
            (work / "PROLET.GRW").write_text(old)
            args = [prolet, "--name", st["name"], "--wave", "PROLET.GRW",
                    "--ini", "filini.ini", "--ocean", "none", "--seamer", "none",
                    "--messages", "none", "--latitude", str(st["lat"]),
                    "--longitude", str(st["lon"]), "--height", str(st["alt"]),
                    "--year", str(y), "--month", str(m), "--day", str(d),
                    "--unknown", "0", "--dlit", str(c["days"]),
                    "--step", str(c["step"]), "--ocnout", c["ocnout"],
                    "--code", str(c["kod"]), "--grw", "PROLET.GRW",
                    "--common", f"{data}/common/"]
            t0 = time.perf_counter()
            r = subprocess.run(args, cwd=work, capture_output=True, text=True)
            times["prolet"] = time.perf_counter() - t0
            if r.returncode:
                msgs.append(f"prolet failed: {r.stderr.strip()}")
            else:
                new = strip_timestamp((work / "RESULTS.DAT").read_text())
                old = (ref / "RESULTS.DAT").read_text()
                if new != old:
                    msgs.append("RESULTS.DAT differs\n" + diff(old, new, "RESULTS.DAT"))
    return c["name"], not msgs, msgs, times


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--atlantida", required=True, type=Path)
    p.add_argument("--prolet", type=Path)
    p.add_argument("--data", type=Path, default=ROOT / "pyprolet" / "data")
    p.add_argument("--only", nargs="*")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--fixed", action="store_true",
                   help="do not emulate the defects of the original (see Options::"
                        "emulate_original_bugs); the cases with PREM or with G "
                        "without LAT_DEP are then expected to differ")
    p.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    a = p.parse_args()
    cases = [c for c in CASES if not a.only or c["name"] in a.only]
    prolet = a.prolet.resolve() if a.prolet else None
    failed = 0
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run_case, c, a.atlantida.resolve(), prolet, a.data.resolve(),
                          a.threads, not a.fixed) for c in cases]
        for f in futs:
            name, ok, msgs, times = f.result()
            t = "  ".join(f"{k} {v:.2f}s" for k, v in times.items())
            print(f"{'OK  ' if ok else 'FAIL'} {name:32s} {t}", flush=True)
            for m in msgs:
                print("     " + m.replace("\n", "\n     "))
            failed += not ok
    print(f"{len(cases) - failed} of {len(cases)} cases identical")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
