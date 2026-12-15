#!/usr/bin/env python3
"""Generate reference outputs with the ORIGINAL (pre-refactoring) programs.

Usage:
    python tests/regression/make_reference.py --atlantida ORIG_ATLANTIDA \
        --prolet ORIG_PROLET --data pyprolet/data --out tests/regression/reference

The original atlantida writes scratch files into ``<data>/DELTA_LAT``
(LAT.txt, MODEL.txt, DELTA.txt).  To keep the data directory untouched and to
allow parallel runs, every case gets a private data tree made of symlinks in
which only those three files are real copies.

Build the original binaries with ``tests/regression/build_original.sh``.
"""
import argparse
import concurrent.futures as cf
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import CASES  # noqa: E402

SCRATCH_FILES = ("LAT.txt", "MODEL.txt", "DELTA.txt")


def private_data(data: Path, where: Path) -> Path:
    priv = where / "data"
    priv.mkdir()
    for entry in data.iterdir():
        if entry.name == "DELTA_LAT":
            dl = priv / "DELTA_LAT"
            dl.mkdir()
            for f in entry.iterdir():
                if f.name in SCRATCH_FILES:
                    shutil.copy2(f, dl / f.name)
                else:
                    (dl / f.name).symlink_to(f.resolve())
        else:
            (priv / entry.name).symlink_to(entry.resolve())
    return priv


def strip_timestamp(text: str) -> str:
    # 2nd line of RESULTS.DAT holds the wall-clock time of the run
    lines = text.splitlines(keepends=True)
    return "".join(l for i, l in enumerate(lines) if i != 1)


def run_case(c, atlantida, prolet, data, out):
    dest = out / c["name"]
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        work = tmp / "work"
        work.mkdir()
        priv = private_data(data, tmp)
        (work / "atlantida.conf").write_text(c["conf"])
        st = c["station"]
        y, m, d = c["date"]
        args = [atlantida, "atlantida.conf", f"{priv}/", "./", st["name"],
                str(st["lat"]), str(st["lon"]), str(st["alt"]),
                str(y), str(m), str(d), str(c["step"]), str(c["days"])]
        subprocess.run(args, cwd=work, stdin=subprocess.DEVNULL,
                       stdout=subprocess.DEVNULL, check=True)
        shutil.copy2(work / "PROLET.GRW", dest / "PROLET.GRW")
        (dest / "atlantida.conf").write_text(c["conf"])
        if not c["prolet"]:
            return c["name"]
        args = [prolet, "--name", st["name"], "--wave", "PROLET.GRW",
                "--ini", "filini.ini", "--ocean", "none", "--seamer", "none",
                "--messages", "none", "--latitude", str(st["lat"]),
                "--longitude", str(st["lon"]), "--height", str(st["alt"]),
                "--year", str(y), "--month", str(m), "--day", str(d),
                "--unknown", "0", "--dlit", str(c["days"]),
                "--step", str(c["step"]), "--ocnout", c["ocnout"],
                "--code", str(c["kod"]), "--grw", "PROLET.GRW",
                "--common", f"{priv}/common/"]
        subprocess.run(args, cwd=work, stdout=subprocess.DEVNULL, check=True)
        text = (work / "RESULTS.DAT").read_text()
        (dest / "RESULTS.DAT").write_text(strip_timestamp(text))
    return c["name"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlantida", required=True, type=Path)
    p.add_argument("--prolet", required=True, type=Path)
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    p.add_argument("--only", nargs="*", help="case names to (re)generate")
    a = p.parse_args()
    cases = [c for c in CASES if not a.only or c["name"] in a.only]
    with cf.ProcessPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run_case, c, a.atlantida.resolve(), a.prolet.resolve(),
                          a.data.resolve(), a.out.resolve()) for c in cases]
        for f in cf.as_completed(futs):
            print("done:", f.result(), flush=True)


if __name__ == "__main__":
    main()
