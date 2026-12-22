# Changes from the original programs

[Русская версия](../ru/changes.md)

The originals are kept in `old_code/`. The new version reproduces their
results bit for bit, except for the cases listed below under "Fixed bugs
that change the results". For comparison with earlier computations, these
two bugs can be switched back on with `--emulate-original-bugs`
(`emulate_original_bugs=True` in Python).

## Fixed bugs that change the results

1. **ATLANTIDA, components G and T without latitude dependence
   (LAT_DEP = N).** The condition `parameters[0] < '7'` is false for the
   letters `G` and `T`, so the two-column delta-factor files were read with
   a three-number format, shifted (for example DF[1] = 0.0067 instead of
   0.0167). The loading in this mode was wrong. For M2 at the station
   Zvenigorod: it was 3.378 nm/s², 346.9°, it is now 4.038 nm/s², 0.9°. The
   latitude dependent variant, not affected by the bug, gives 4.032 nm/s²,
   0.9°.
2. **ATLANTIDA, Earth model PREM.** In the function `delta()` the model
   flags were not initialised, and the IASP91 wave group tables were in fact
   used for PREM. The PREM tables are used now. For the strain components
   7, 8, 9 the original opened `PREM_koef_NEW_H_and_L.txt`, which is not in
   the data set; `PREM_koef_NEW_H_and_L_NORES.txt` is used (in the mode
   `emulate_original_bugs` the IASP91 table, as before).

## Other fixes in ATLANTIDA

3. The number of waves in the header of the ocean part of `PROLET.GRW`
   equals the number of lines written; before, it counted the waves missing
   from the model.
4. Latitude dependent delta-factors in the southern hemisphere: the table
   was read past its end; the symmetric latitude is used now.
5. Waves of species 0 (MF, PHI1, SIG1) get the diurnal delta-factors; before,
   they got those left over from the previous wave.
6. The model `NAO99b` is recognised; before, the prefix `NAOb` was expected.
7. Model files are looked up in the data directory, not in the current
   directory; `PROLET.GRW` is written to the given output directory (the
   argument was ignored); nothing is written to the data directory (before,
   `LAT.txt`, `MODEL.txt`, `DELTA.txt` appeared there).
8. Configuration errors and missing files give a message and exit status 1
   (an exception in Python) instead of waiting for a key (`getchar()`) or
   undefined behaviour. Combinations without data (see the table in the user
   guide) are reported explicitly.
9. The grid computation is written to `GRID_<wave>.txt` (the result was not
   saved before), allows several waves, uses the node latitude with LAT_DEP,
   and is allowed only for the components G and 2. For other components it
   gave wrong values, because it used the Legendre functions computed for G
   and 2.
10. The command line program checks the numbers in its arguments (before,
    `abc` was taken for 0).
11. The unused computation of Love numbers in `delta()` (integration over
    three files of ~86 thousand lines each) was removed.

## Fixes in PROLET

1. **Components 7, 8, 9 work.** Before, the program crashed. The cause were
   seven scratch files (`ssampl.txt`, `pr.txt`, `EX.TXT`, `waf.txt`,
   `deltaf.txt`, `amp.txt`, `sumampl.txt`): their reading loops had the form
   `DO WHILE (IS_IOSTAT_END(unit))` with a unit number instead of `IOSTAT`
   and either never ran or crashed. This code was removed.
2. The ocean column (`prdata(:,3)`) is filled for the components 2–9; before,
   column 2 was overwritten.
3. The amplitude of the main wave of a group in the protocol `RESULTS.PRN`
   for the components 2–9 is computed from the solid Earth amplitudes; before,
   it came from uninitialised arrays.
4. **Errors do not terminate the process.** Instead of `STOP` the error is
   passed up: the command line program prints a message and exits with
   status 1, Python gets the exception `ProletError`. Cases where the checks
   had been commented out were found and fixed:
   * a truncated `PROLET.GRW` caused an endless loop;
   * an unknown wave name caused an out-of-bounds access;
   * an invalid frequency group led to an undefined wave number;
   * an invalid parameter crashed the program on re-entry (`ALLOCATE` of an
     allocated array).
5. Repeated calls from Python in one process work: the static variables are
   reset. Before, for example, switching `ocnout` from Y to N caused a
   segfault.
6. The table `Delta_T.dat` is read once, not at every step of the prediction.
7. `WAVE-B.LST` is no longer created in the data directory.
8. Command line program: the output formats were fixed (gfortran ≥ 13
   rejected them), the defaults were fixed, `--help` was added.

9. **Artifacts of the Windows version were removed.** The parameter dialog
   loop of `BEGIN`, the file `filini.ini` (the original read the parameters
   from `PROLET.INI` and saved them back; the 2024 port only wrote it) and
   the progress window calls (`SARDINIT`, `SARDTIME`) are gone, together
   with unused routines (`OPENFL`, `EXITLI`, `SUFFIX`, `INTERFIX`,
   `ADDPOINT`, `ABCHECK`, `SMALET`), arguments and variables. The argument
   `filini` of `prolet` is kept for compatibility and ignored.
10. An invalid step is an error; the original silently replaced it by the
    nearest valid one, so the user got a prediction with another step.
11. `RESULTS.PRN` names the output file `RESULTS.DAT`; before, it showed the
    third element of `filnam` (`none` in the 2024 port).
12. **Dates after the end of the table `Delta_T.dat` (after June 2017).** The
    limit `YYYYMMDD` was not set in this case, and the ΔT correction in the
    loop could stay uninitialised. The prediction was then shifted by about
    69 s (up to 0.3 µGal), at random from run to run. The original has the
    same bug. The references (2013) are not affected by the fix.

## New features

* The `pyprolet` command (`atlantida`, `prolet`, `predict`) and Python
  functions with the same parameters; the class `AtlantidaConfig`.
* The report `OCEAN_LOAD.txt`: total effect, loading and attraction for every
  wave in the units of the prediction.
* Multithreaded ATLANTIDA (`--threads`).
* Regression tests against the results of the original (`make check`,
  `make check-python`).
* Building and running on Windows (GCC of MinGW-w64) with the same results; the
  build option `data=false`: installation without the data.
* Station names and paths with non-ASCII characters (`UnicodeEncodeError` on
  any system before); a relative `data` path in `pyprolet.prolet()` (it was
  taken relative to `output` before).

## Performance

| | Original | New version |
| --- | --- | --- |
| ATLANTIDA, FES2014, 14 waves | 42 s | 3.1 s (1 thread), 1.0 s (8 threads) |
| PROLET, 2 days with a 1-minute step | 1.4 s | 0.14 s |
