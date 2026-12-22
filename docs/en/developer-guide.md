# Developer guide

[Русская версия](../ru/developer-guide.md)

For those who will change the code: how the programs work, the rules that
must not be broken, and how to check a change.

## Contents

1. [History](#1-history)
2. [Repository layout](#2-repository-layout)
3. [Building](#3-building)
4. [ATLANTIDA (C++)](#4-atlantida-c)
5. [PROLET (Fortran)](#5-prolet-fortran)
6. [Python layer](#6-python-layer)
7. [Reproducibility of the results](#7-reproducibility-of-the-results)
8. [Regression tests](#8-regression-tests)
9. [Making changes](#9-making-changes)

---

## 1. History

* **ATLANTIDA** (C++) was started by Boyarsky and further developed by
  Spiridonov.
* **PROLET** (Fortran) is based on ETERNA by H.-G. Wenzel (the routines
  `ETPOTA`, `ETASTE`, `ETLOVE`, `GEODESY`, `ECOF30`; the comments say
  "modified by E. Boyarsky").
* In 2024 Python modules were added (pybind11 and f2py); that version is
  kept in `old_code/python_port_2024/`.
* The code was then completely refactored: ATLANTIDA was split into modules
  and became 13 times faster on one thread and 40 times faster on eight;
  scratch files and dead code were removed from PROLET, `STOP` was replaced
  by error propagation, the `pyprolet` command and regression tests were
  added. The results are bit-for-bit identical to the original. The
  behaviour changes are listed in [changes.md](changes.md).

The sources of all previous versions are kept unchanged in `old_code/`.

## 2. Repository layout

```text
src/atlantida/        ATLANTIDA, C++17
  atlantida.hpp       public interface: Station, Period, Options, Result, run()
  internal.hpp        internal declarations
  tables.cpp          tables of the waves and ocean models
  config.cpp          reading of atlantida.conf
  textio.cpp          fast exact number parsing, TokenReader
  delta.cpp           PROLET.GRW wave groups, delta-factors, latitude interpolation
  synthesis.cpp       Legendre functions, model coefficients, synthesis
  atlantida.cpp       run(): checks, parallel computation, output files
  main.cpp            command line program build/atlantida
  python.cpp          Python module atlantida (pybind11)
src/prolet/           PROLET, Fortran
  errors.f90          module prolet_errors: error state
  text.f90            prolet_text: strings, opening files, messages
  time.f90            prolet_time: calendar, time scales, Delta_T
  eterna.f90          eterna: ETERNA routines
  wave_groups.f90     wave_groups: reading the groups and ocean part of PROLET.GRW
  prolet.f90          modules inout (results) and routines (prolet, BEGIN)
  main.f90            command line program build/prolet
pyprolet/             Python package
  api.py              atlantida(), prolet(), predict()
  cli.py              the pyprolet command
  config.py           AtlantidaConfig
  core.py             previous classes Atlantida, Prolet; ProletError
  data/               data (≈1 GB)
tests/regression/     regression tests (section 8)
test/                 run examples (run.sh, run.py)
old_code/             sources of the previous versions; unused_data/: data files not read by the programs
docs/                 documentation (ru, en)
Makefile              command line programs, tests, building the originals
meson.build, pyproject.toml   building the Python package
```

## 3. Building

| Command | Result |
| --- | --- |
| `make` | `build/atlantida`, `build/prolet` |
| `make check` | regression test of the command line programs |
| `make check-python PYMOD=builddir` | regression test of the Python modules and functions |
| `make original` | the original programs in `build/original/` |
| `meson setup builddir && ninja -C builddir` | modules `atlantida*.so`, `mprolet*.so` (Windows: `*.pyd`) |
| `pip install .` | the whole package (meson-python) |
| `pip install . -Csetup-args=-Ddata=false` | the package without the data (option `data` in `meson_options.txt`) |

Required flag: `-ffp-contract=off` for C, C++ and Fortran (set in `Makefile`
and `meson.build`). `-ffast-math` and `-Ofast` are forbidden (section 7).

The `mprolet` module: f2py processes only `src/prolet/prolet.f90`, i.e. the
modules `inout` and `routines`. The other Fortran modules are compiled as
ordinary sources into the same library. The file order in `meson.build` and
`Makefile` matters: `errors → text → time → eterna → wave_groups → prolet`.

### Windows

Built by the GCC of WinLibs (MinGW-w64, UCRT); the commands are the same, with
`mingw32-make` for `make` (`sh` is not needed, except for `make original`,
which has not been tested on Windows). The differences, all conditional on
Windows:

* **Compiler.** `meson.build` stops the build if the compiler is not GCC.
* **Static linking** (`-static`). Python does not look for the DLLs of
  extension modules in `PATH`, so with the dynamic `libgfortran-5.dll` the
  module does not load even when GCC is in `PATH`. `mprolet` is linked by
  gfortran (`link_language`): it adds `libquadmath`, which the static
  `libgfortran` needs.
* **`__USE_MINGW_ANSI_STDIO=1`.** `printf` and `scanf` are those of MinGW-w64,
  where `%Lf` is the 80-bit `long double`; in UCRT it is `double`.
* **Paths.** `std::filesystem::path` holds `wchar_t`, files are opened by
  `_wfopen`. `char` strings in C++ are UTF-8 (`main.cpp` takes the arguments
  from `GetCommandLineW`). Fortran opens files with the ANSI functions, so
  `core.fortran_text` encodes the paths in the system code page.

Bit-for-bit agreement is verified: 19 of 19 cases for the command line
programs and for the modules of Python 3.12 and 3.14, with the references
produced on Linux.

## 4. ATLANTIDA (C++)

### Order of the computation (`run()` in `atlantida.cpp`)

1. `read_config` reads `atlantida.conf` with the same stdio calls as the
   original, so that unusual files are understood in the same way, and
   checks the combinations of parameters.
2. The station and period are checked; with the groups on, the frequency
   band is widened to the group boundaries (`widen_band`), and waves outside
   the band or missing from the model are excluded.
3. `write_tidal_groups` produces the `TIDALPARAM=` lines (the former
   function `delta()` of the original).
4. Delta-factors per degree: one table per wave species
   (`read_degree_factors`) or latitude dependent ones
   (`lat_dependent_factors`).
5. The Legendre functions are computed **once per station** (`legendre`),
   the `cos/sin(kλ)` table once per longitude (`lon_table`).
6. The waves are computed in parallel (`parallel_for`): reading the
   coefficients (`read_coefficients`), synthesis (`synthesize`), amplitudes
   and phases (`finish_point`).
7. Writing `PROLET.GRW`, `OCEAN_LOAD.txt` or `GRID_<wave>.txt`.

### Where the speed comes from

| Before | Now |
| --- | --- |
| `strtold` for numbers with exponents down to 10⁻¹³⁰⁰ (~1.3 µs per number) | exact fast parser (`textio.cpp`) |
| Legendre functions for every wave | once per station |
| `cosl/sinl(kλ)` inside the synthesis loop (~10 million calls per wave) | a table per longitude |
| waves one after another | in parallel |

Result for FES2014 and 14 waves: 42 s → 3.1 s on one thread, 1.0 s on eight.

### Number parsing (`textio.cpp`)

The coefficient files contain about 10⁸ numbers. `parse_real` returns
**the same** `long double` as `strtold`:

* ≤ 19 significant digits and |exponent| ≤ 27: an exact multiplication or
  division (Clinger's algorithm);
* otherwise: the 64-bit mantissa is multiplied by a 128-bit approximation of
  10^e from a table built at start-up with exact big-integer arithmetic
  (e ∈ [−5000, 5000]), and the result is checked for being unambiguous (the
  idea of the Eisel–Lemire algorithm);
* if it is ambiguous: `strtold`.

The agreement with `strtold` was verified on 120 million numbers (all data
files and random numbers over the whole exponent range).

### Python module `atlantida` (`python.cpp`)

* `core(...)` is the function of the 2024 module (12 arguments, returns 0).
* `compute(...)` returns a dictionary with the waves, grids and files.
* Coordinates are passed to C++ through their decimal text
  (`repr(float)` → `strtold`), so `55.7` in Python gives the same
  `long double` as `55.7` on the command line.
* The GIL is released during the computation; `atlantida::Error` becomes the
  exception `atlantida.Error` (a `RuntimeError`).

## 5. PROLET (Fortran)

### Modules

| Module | Contents |
| --- | --- |
| `prolet_errors` | `RAISE`, `FAILED`, `CLEAR_ERROR`, `error_code`, `error_message` |
| `prolet_text` | `STOPREAD`, `STOP666`, `OPENFL`, `CAPLET`, `ADDPOINT`, … |
| `prolet_time` | `CHTIM`, `TIMCH`, `UTC2TDT` (the Delta_T table is read once and kept in the module), `GETTIM0`, … |
| `eterna` | `ETPOTA`, `ETASTE`, `OPEWAV`, `GEODESY`, `ETLOVE`, `ECOF30` |
| `wave_groups` | `INLISP`, `READGRWOPIS`, `FREQNUMBR`, `MAINWAVE`, `NAMENUMR` |
| `inout` | results for Python: `date_time(nres, 6)`, `prdata(nres, 1 or 3)` |
| `routines` | `prolet` (entry point), `last_error`, `BEGIN` |

### Error handling

The library never executes `STOP`: called from Python, it would terminate
the interpreter. The rules:

1. A routine that finds an error calls `CALL RAISE('text', code)` and
   returns. The first error is kept. Codes: 1 data or parameters, 2 file,
   3 read, 4 not implemented.
2. After every call that can fail, the caller checks
   `IF (FAILED()) RETURN` (in `prolet`: `GOTO 900`).
3. Label 900 in `prolet` closes all units, deletes `RESULTS.DAT` and leaves
   empty `prdata`/`date_time`.
4. `prolet` calls `CLEAR_ERROR` at the start; the state is read with
   `last_error(code, message)`.
5. Every `OPEN` and every `READ` from a file has `IOSTAT`; otherwise an I/O
   error would stop the process inside the gfortran runtime.

### Repeated calls

In Fortran, variables initialised in their declarations implicitly have the
`SAVE` attribute. `prolet`, `INLISP` and `READGRWOPIS` therefore reset them
explicitly on every call; otherwise a second call from Python would work
with the leftovers of the first one.

## 6. Python layer

* `pyprolet/config.py`: `AtlantidaConfig` checks the parameters, reads and
  writes `atlantida.conf`. Numbers are written with `repr(float)`, so
  ATLANTIDA reads them as the same number typed by hand.
* `pyprolet/api.py`: the functions `atlantida`, `prolet`, `predict`. A
  changed configuration is written to a temporary file. The call of
  `mprolet.routines.prolet` is protected by a lock and runs in the output
  directory.
* `pyprolet/cli.py`: argparse; every option corresponds to a function
  parameter. The modules `atlantida` and `mprolet` are imported only when a
  command runs, so `--help` works without them.
* `pyprolet/core.py`: the previous classes (compatibility), `ProletError`,
  `check_prolet()`.

## 7. Reproducibility of the results

The new programs reproduce the original **bit for bit**. This is the main
criterion of the refactoring's correctness, so the following rules must not
be broken:

* **Types and order of operations.** The expressions were taken from the
  original together with their types (`long double`, `double`, `float` are
  mixed as they were). Reordering factors, factoring out a common term or
  replacing `float` with `double` changes the last digits.
* **`-ffp-contract=off`.** Without it the compiler fuses multiplication and
  addition into FMA, and the result changes.
* **`PI`** is a `double` value widened to `long double`, as in the original.
* **Text conversions.** The original passed intermediate values through
  files (`%.6Lf` for the latitude, `%.10Le` for the delta-factors); the same
  roundings are reproduced in memory.
* **Platform.** `long double` must be 80-bit (x86-64); on ARM and other
  platforms the results will differ.
* **Two bugs of the original** are fixed, but can be switched back on with
  `emulate_original_bugs` (`--emulate-original-bugs`). The flag exists only
  for the comparison with the reference results; see
  [changes.md](changes.md).

## 8. Regression tests

```text
tests/regression/
  cases.py            19 cases: components G, 2…9, PREM/IASP91/AK135, phases,
                      dissipation, mass correction, south, band, groups only
  reference/<case>/   reference results of the original programs: PROLET.GRW, RESULTS.DAT
  make_reference.py   produces the references with the original programs
  build_original.sh   builds the originals from old_code/
  check.py            compares the command line programs (make check)
  check_python.py     the same through the modules atlantida and mprolet
  check_api.py        the same through pyprolet.atlantida() and prolet(),
                      also with a configuration written by AtlantidaConfig
```

* `PROLET.GRW` is compared byte for byte, `RESULTS.DAT` byte for byte
  except for the second line (time of the run). CRLF and LF line ends are
  taken as equal: on Windows CRLF is written by the programs and inserted by
  git (`core.autocrlf`).
* By default the check emulates the bugs of the original. `check.py --fixed`
  runs the fixed version: exactly the PREM cases and the G cases without
  latitude dependence must then differ.

Regenerating the references (needs the compilers and pybind11):

```sh
sh tests/regression/build_original.sh build/original
python3 tests/regression/make_reference.py --atlantida build/original/atlantida_orig \
        --prolet build/original/prolet_orig --data pyprolet/data --out tests/regression/reference
```

## 9. Making changes

1. **Refactoring that keeps the results.** After the change run `make check`
   and `make check-python`; all 19 cases must pass.
2. **Intentional change of the results** (a bug fix, a new correction):
   * if the old behaviour is needed for the comparison with the references,
     make it switchable with `emulate_original_bugs`;
   * otherwise justify the difference and update the references in a
     separate commit;
   * describe the change in `docs/*/changes.md`.
3. **New parameter.** Add it to `Config` (C++) or to the parameters of
   `prolet`, then to `AtlantidaConfig`, `api.py` and `cli.py` (same names),
   to the documentation in both languages and, if needed, a case with a
   reference to `cases.py`.
4. **Fortran code.** No `STOP`; errors through `RAISE`; `FAILED()` checks
   after calls; `IOSTAT` in every `OPEN` and every `READ` from a file.
5. **New ocean model.** A line in `MODELS` (`tables.cpp`): directory, file
   prefix, degree, wave mask, latitude limits. Then a value in
   `enum OceanModel`, name parsing in `config.cpp`, `OCEAN_MODELS` in
   `pyprolet/config.py` and the model table in the documentation.
