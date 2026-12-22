# User guide

[Русская версия](../ru/user-guide.md)

## Contents

1. [What the programs compute](#1-what-the-programs-compute)
2. [Installation](#2-installation)
3. [Quick start](#3-quick-start)
4. [Concepts and parameters](#4-concepts-and-parameters)
5. [The pyprolet command](#5-the-pyprolet-command)
6. [Python API](#6-python-api)
7. [The atlantida.conf file](#7-the-atlantidaconf-file)
8. [Output files](#8-output-files)
9. [Data directory](#9-data-directory)
10. [Programs build/atlantida and build/prolet](#10-programs-buildatlantida-and-buildprolet)
11. [Errors and their causes](#11-errors-and-their-causes)
12. [Limitations](#12-limitations)

---

## 1. What the programs compute

The package consists of two programs that are usually run one after the other.

**ATLANTIDA** computes the effect of ocean tides at a station: the loading of
the Earth's crust by the water masses and the gravitational attraction of
these masses. The computation is a spherical harmonic synthesis of an ocean
tide model (for example FES2014) with the delta-factors of an elastic Earth
model (PREM, IASP91, AK135). For every wave (M2, O1, K1 …) it gives the
amplitude and phase of the effect. ATLANTIDA also builds the table of tidal
wave groups with the solid Earth delta-factors and writes everything to the
file `PROLET.GRW`.

**PROLET** (based on the ETERNA program by H.-G. Wenzel, Tamura 1987 tidal
potential, 1200 waves) predicts the tide at the station: a time series with
a given step. The prediction is the sum of the solid Earth tide (from the
wave groups of `PROLET.GRW`) and the ocean loading (from the waves of the
same file).

```text
atlantida.conf ─┐
station         ├─► ATLANTIDA ─► PROLET.GRW ─► PROLET ─► RESULTS.DAT (prediction)
models, data   ─┘        │                        │
                         └─► OCEAN_LOAD.txt       └─► RESULTS.PRN (protocol)
```

The following **components** are computed (the units are the same in
`OCEAN_LOAD.txt`, `PROLET.GRW` and the prediction):

| Code | Component | Units |
| --- | --- | --- |
| `G` | gravity (code 0 in PROLET) | nm/s² |
| `2` | vertical displacement | mm |
| `3`, `4` | horizontal displacement: north–south, west–east | mm |
| `5`, `6` | tilt: north–south, west–east | nrad |
| `T` | tilt in both directions at once (ATLANTIDA only, no `PROLET.GRW`) | nrad |
| `7`, `8`, `9` | horizontal strains XX, YY and shear strain | nanostrain (10⁻⁹) |

## 2. Installation

### Requirements

* Linux, Windows (GCC of MinGW-w64, see below) or another system on x86-64: the computations use the 80-bit
  `long double`, on which the bit-for-bit reproducibility depends;
* g++ with C++17 and gfortran;
* Python ≥ 3.12 with `numpy`, `pandas`; for building also `meson-python`,
  `pybind11`, `ninja`.

### Python package and the `pyprolet` command

```sh
pip install .
```

This installs the modules `atlantida` (C++, pybind11) and `mprolet`
(Fortran, f2py), the package `pyprolet` with the data, and the command
`pyprolet`.

> The data directory `pyprolet/data` takes about 1 GB (almost all of
> it is the FES2014 model, 0.9 GB) and is copied on
> installation. The data can be kept elsewhere and given with the `--data`
> option (`data=` in Python).

To build the modules without installing them:

```sh
meson setup builddir && ninja -C builddir
PYTHONPATH=builddir:. python -m pyprolet --help
```

To install without copying the data, switch them off with a build option and
give the directory yourself:

```sh
pip install . -Csetup-args=-Ddata=false
pyprolet predict ... --data /path/to/data
```

### Windows

GCC with the 80-bit `long double` and gfortran are required. MSVC does not
work: its `long double` is `double`, and it has no Fortran compiler. Tested
with WinLibs (POSIX, UCRT), GCC 16.2, and Python 3.12 and 3.14:

```powershell
winget install BrechtSanders.WinLibs.POSIX.UCRT    # then open a new terminal
pip install .
```

* GCC is needed only for building. Its libraries are linked statically into
  the modules, and the installed package works without GCC in `PATH`.
* If another compiler is installed, meson may choose it; the build then stops
  with the message `GCC … is required`. Set `CC=gcc`, `CXX=g++`,
  `FC=gfortran`.
* Without installing: `meson setup builddir; ninja -C builddir`, then
  `$env:PYTHONPATH = "builddir;."; python -m pyprolet --help`.
* The command line programs are built by `mingw32-make` (part of WinLibs).
* Paths may contain non-Latin letters and spaces. PROLET opens files with the
  ANSI functions, so the paths of `PROLET.GRW` and of the data must consist of
  characters of the system code page; otherwise `ValueError` is raised.
* The text files of the results have CRLF line ends. The numbers are the same
  as on Linux.

### Command line programs

```sh
make            # build/atlantida and build/prolet
```

These programs repeat the interface of the originals and are mainly used by
the regression tests. For everyday work the `pyprolet` command is more
convenient.

## 3. Quick start

Gravity tide prediction with ocean loading for two days with a 30-minute step:

```sh
pyprolet predict --lat 55.7 --lon 36.758 --height 194 --station zven \
                 --start 2013-06-29 --days 2 --step 30 -o out --csv out/tide.csv
```

The directory `out` will contain `PROLET.GRW`, `OCEAN_LOAD.txt`,
`RESULTS.DAT`, `RESULTS.PRN` and `tide.csv`. The table of the
ocean loading per wave and a summary of the prediction are printed.

The same in Python:

```python
import pyprolet

res = pyprolet.predict(latitude=55.7, longitude=36.758, height=194, station="zven",
                       start="2013-06-29", days=2, step=30, output="out")
print(res.load.waves)     # loading per wave: wave, species, component, amplitude, phase
print(res.tide.data)      # prediction: time, total, body, ocean
```

Ocean loading only, Earth model PREM, four waves:

```sh
pyprolet atlantida --lat 55.7 --lon 36.758 --earth-model PREM --waves M2,S2,K1,O1 -o out
```

Prediction from an existing `PROLET.GRW`:

```sh
pyprolet prolet out/PROLET.GRW --lat 55.7 --lon 36.758 --height 194 \
                --start 2013-06-29T06 --days 1 --step 10 -o out
```

## 4. Concepts and parameters

### Station and period

* **Latitude and longitude** in degrees; latitude from −90 to 90, longitude
  from −180 to 180 (east positive).
* **Height** in metres, from −9000 to 9000; ATLANTIDA rounds it to whole
  metres.
* **Start**: a date and a whole hour (`2013-06-29`, `2013-06-29T06`), UTC.
* **Duration** in days, up to 9800.
* **Step**: a whole number of minutes that divides 1440 (1, 2, 3, 4, 5, 6,
  8, 10, 12, 15, 20, 30, 60, … 1440) or is a multiple of 1440. Any other
  step is an error (the original program silently replaced it by the
  nearest valid one).

### Waves

ATLANTIDA knows 20 waves:

`M2 O1 K1 P1 Q1 K2 N2 S2 J1 MF 2N2 PHI1 PI1 SIG1 T2 L2 S1 R2 M1 OO1`

The default selection is 14 waves: `M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 T2 L2 S1 R2`.
A wave missing from the chosen ocean model is skipped with a message.

### Ocean tide models

| Model | Degree | Waves | Latitude | Included |
| --- | --- | --- | --- | --- |
| FES2014 | 1120 | M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 T2 L2 S1 R2 | all | yes |
| FES2012 | 1120 | M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 T2 L2 S1 R2 | all | no |
| FES95 | 720 | M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 PHI1 PI1 SIG1 T2 | ≥ −85° | no |
| CSR4 | 720 | M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 T2 L2 M1 OO1 | all | no |
| CSR3 | 720 | M2 O1 K1 P1 Q1 K2 N2 S2 | ≥ −78° | no |
| NAO99b | 720 | M2 O1 K1 P1 Q1 K2 N2 S2 J1 2N2 T2 L2 | −89.75…89.75° | no |
| SCW80 | 720 | M2 O1 K1 P1 Q1 K2 N2 S2 MF | ≥ −78° | no |

Section [9](#9-data-directory) describes how to add the files of a model.

### Earth models and delta-factors

* **PREM**, **IASP91**, **AK135** are Earth structure models. They define
  the load delta-factors (per degree of the expansion) and the tables of the
  wave groups. For AK135 the group tables of IASP91 are used.
* **Dissipation** (`dissipation`): mantle anelasticity, i.e. frequency
  dependent delta-factors.
* **Mass conservation correction** (`mass_correction`) sets the degree-0
  term of the ocean model to zero.
* **Latitude dependence** (`lat_dep`): delta-factors interpolated to the
  station latitude. It applies to gravity (G) only and only to PREM and
  IASP91; for other components it is switched off automatically.

Not every combination of component, Earth model and dissipation has
delta-factor tables:

| Component | PREM | IASP91 | AK135 |
| --- | --- | --- | --- |
| G | with and without dissipation | with and without dissipation | with dissipation only |
| 2 | with dissipation only | with and without dissipation | no |
| 3, 4 | with dissipation only | with dissipation only | no |
| 5, 6, T | with and without dissipation | with and without dissipation | no |
| 7, 8, 9 | with dissipation only | with dissipation only | no |

An invalid combination gives the error `no delta-factors for component …`.

For PREM and the strain components 7, 8, 9 the wave groups are taken from
`DELTA_LAT/PREM_koef_NEW_H_and_L_NORES.txt` (the table without the
resonance; it is the only PREM strain table in the data set).

### Phases

* `local` (default): local phases;
* `greenwich`: Greenwich phases.

Use local phases for the PROLET prediction. Greenwich phases are useful for
comparison with other software.

### Wave groups and frequency band

`PROLET.GRW` contains the solid Earth tide wave groups (`TIDALPARAM=`):
frequency range, delta-factor and phase shift. The band `band` (default
0–3.94 cycles/day) selects the groups written. Its limits are widened to the
group boundaries. Ocean loading waves outside the band are excluded.

**Groups of ETERNA and ETGTAB (g9).** PROLET multiplies all waves of a group
by the same delta-factor. ETERNA and ETGTAB assign it to the main wave and
multiply it, for the other waves of the group, by the ratio of the model
factors (waves of degree 3 and 4, the resonance near K1). An `etgtab.ini` with
14 wide groups copied to `PROLET.GRW` as it is therefore differs from g9 by up
to 0.4 µGal. To repeat g9, the wide groups have to be split into parts with
converted factors; the difference is then within 0.01 µGal. The tables of
ATLANTIDA itself are not affected: such waves have their own groups there.

The options `groups` and `ocean_load` include the groups and the ocean part
in `PROLET.GRW`. At least one of them must be on; a prediction needs the
groups.

### Grid

Instead of a station, the loading can be computed at the nodes of a
latitude–longitude grid (`--grid LAT1 LAT2 DLAT LON1 LON2 DLON`). The result
is written to `GRID_<wave>.txt`; no `PROLET.GRW` is written in this mode.
The grid is available for the components G and 2.

## 5. The pyprolet command

```text
pyprolet atlantida [options]                ocean loading → PROLET.GRW, OCEAN_LOAD.txt
pyprolet prolet PROLET.GRW [options]        prediction → RESULTS.DAT, RESULTS.PRN
pyprolet predict [options]                  both
```

Without installation run it as `python -m pyprolet`. `pyprolet COMMAND --help`
lists all options.

### Common options

| Option | Meaning | Default |
| --- | --- | --- |
| `--lat`, `--latitude DEG` | latitude | required |
| `--lon`, `--longitude DEG` | longitude | required |
| `--height M` | height | 0 |
| `--station`, `--name NAME` | station name (up to 12 characters in PROLET) | `station` |
| `--start YYYY-MM-DD[THH]` | start | required for `prolet`, `predict` |
| `--days DAYS` | duration, days | 1 |
| `--step MIN` | step, minutes | 60 |
| `-o`, `--output DIR` | output directory (created if needed) | current |
| `--data DIR` | data directory | installed with the package |
| `-q`, `--quiet` | print nothing but errors | |

### ATLANTIDA parameters (`atlantida`, `predict`)

| Option | Meaning |
| --- | --- |
| `-c`, `--config FILE` | `atlantida.conf`; without it the defaults apply (section [7](#7-the-atlantidaconf-file)) |
| `--waves M2,O1,…` or `all` | waves |
| `--ocean-model NAME` | CSR3, CSR4, NAO99b, FES95, FES2012, FES2014, SCW80 |
| `--earth-model NAME` | PREM, IASP91, AK135 |
| `--component C` | G, T, 2…9 (`T` in `atlantida` only) |
| `--phases local\|greenwich` | phases |
| `--dissipation` / `--no-dissipation` | dissipation |
| `--mass-correction` / `--no-mass-correction` | mass conservation correction |
| `--lat-dep` / `--no-lat-dep` | latitude dependent delta-factors |
| `--groups` / `--no-groups` | wave groups in `PROLET.GRW` (`atlantida` only) |
| `--ocean-load` / `--no-ocean-load` | ocean loading (`atlantida` only) |
| `--grid LAT1 LAT2 DLAT LON1 LON2 DLON` | computation on a grid (`atlantida` only) |
| `--band F1 F2` | frequency band of the groups, cycles/day |
| `--threads N` | number of threads (0: all cores) |
| `--load-csv FILE` | write the loading table to CSV |
| `--emulate-original-bugs` | reproduce two bugs of the original (tests only, `atlantida` only) |

With `-c FILE`, the options change only the parameters they name.

### PROLET parameters (`prolet`, `predict`)

| Option | Meaning | Default |
| --- | --- | --- |
| `--component C` | G, 2…9 (`prolet` only; `predict` uses the ATLANTIDA component) | G |
| `--ocean` / `--no-ocean` | prediction with or without the ocean loading | with |
| `--csv FILE` | write the prediction to CSV | |

> The PROLET component must be the one `PROLET.GRW` was computed for. It is
> not written in the file and is not checked. In `predict` the components
> always match.

### Exit status

| Status | Meaning |
| --- | --- |
| 0 | success |
| 1 | error in data, parameters or files; message `pyprolet: …` |
| 2 | invalid command line options |

### Examples

```sh
# vertical displacement, Greenwich phases, loading table to CSV
pyprolet atlantida --lat 55.7 --lon 36.758 --component 2 --phases greenwich \
                   --no-groups -o out --load-csv out/load.csv

# grid for M2 and K1
pyprolet atlantida --lat 50 --lon 30 --waves M2,K1 --grid 50 52 0.5 30 32 0.5 -o grid

# configuration from a file with another Earth model
pyprolet predict -c atlantida.conf --earth-model PREM \
                 --lat -33.45 --lon -70.66 --height 520 --start 2020-01-01 --days 7 -o sant

# solid Earth tide without ocean loading
pyprolet predict --lat 55.7 --lon 36.758 --start 2013-06-29 --no-ocean -o body
```

## 6. Python API

```python
import pyprolet
```

The parameters of the functions are the options of the `pyprolet` command.

### `pyprolet.atlantida(config=None, *, latitude, longitude, ...) → LoadResult`

| Parameter | Meaning |
| --- | --- |
| `config` | path of `atlantida.conf`, an `AtlantidaConfig` or `None` (defaults) |
| `latitude`, `longitude`, `height=0`, `station="station"` | station |
| `start=None`, `days=1`, `step=60` | period; ATLANTIDA only checks it |
| `output="."` | output directory |
| `data=None` | data directory |
| `threads=0`, `verbose=False` | number of threads; progress messages |
| `emulate_original_bugs=False` | regression tests only |
| `waves`, `ocean_model`, `earth_model`, `component`, `phases`, `dissipation`, `mass_correction`, `lat_dep`, `groups`, `ocean_load`, `grid`, `band` | changes of the configuration |

The result `LoadResult`:

* `waves`: DataFrame with the columns `wave`, `species` (0 long period,
  1 diurnal, 2 semidiurnal), `component`, `amplitude`, `phase`. Values of
  `component`: `total` (total effect), `load` (loading), `attraction`
  (attraction). For the tilt `T` they are prefixed with `SN_`/`EW_`; for
  displacements and strains only `total` is given;
* `grids`: dictionary `{wave: DataFrame latitude, longitude, amplitude, phase}`
  for a grid;
* `files`: paths of the written files; `grw`: path of `PROLET.GRW` or `None`;
* `config`: the configuration used (`None` if a file was used unchanged).

### `pyprolet.prolet(grw, *, latitude, longitude, start, ...) → TideResult`

| Parameter | Meaning |
| --- | --- |
| `grw` | path of `PROLET.GRW` |
| `latitude`, `longitude`, `height=0`, `station="station"` | station |
| `start` | `datetime`, `date`, tuple `(year, month, day[, hour])` or string `"YYYY-MM-DD[ HH]"` |
| `days=1`, `step=60` | duration (days), step (minutes) |
| `component="G"` | G, 2…9 |
| `ocean=True` | with the ocean loading |
| `output="."`, `data=None` | output directory, data directory |

The result `TideResult`:

* `data`: DataFrame with `time` (datetime, UTC), `total`, and with
  `ocean=True` also `body` (solid Earth) and `ocean` (ocean);
  `total = body + ocean`;
* `files`: `RESULTS.DAT`, `RESULTS.PRN`.

PROLET writes its files to the current directory, so `prolet()` changes to
`output` during the call. Concurrent calls from several threads run one at
a time. All threads of the process see the change of the current directory,
so in a multi-threaded program give `output`, `data` and the paths of your own
files as absolute paths, and a separate `output` directory to every call.

### `pyprolet.predict(config=None, *, latitude, longitude, start, ...) → PredictResult`

Runs `atlantida()`, then `prolet()` on the resulting `PROLET.GRW` with the
same component. The parameters are those of both functions plus
`ocean=True`. The result has the fields `load` (`LoadResult`) and `tide`
(`TideResult`).

### `pyprolet.AtlantidaConfig`

An immutable object holding the parameters of `atlantida.conf`:

```python
from pyprolet import AtlantidaConfig

cfg = AtlantidaConfig.read("atlantida.conf")          # or AtlantidaConfig()
cfg = cfg.replace(earth_model="PREM", waves=["M2", "S2"])
cfg.write("prem.conf")
print(cfg.text())
```

Fields: `waves`, `ocean_load`, `groups`, `lat_dep`, `component`, `phases`,
`dissipation`, `mass_correction`, `ocean_model`, `earth_model`, `grid`
(`None` or 6 numbers), `band`. The values are checked on creation; an error
raises `ValueError`.

### Errors

| Exception | When |
| --- | --- |
| `ValueError` | invalid parameters (checked before the computation) |
| `atlantida.Error` | ATLANTIDA error: missing data file, invalid combination of parameters |
| `pyprolet.ProletError` | PROLET error; field `code`: 1 data or parameters, 2 file not found or cannot be opened, 3 read error or unexpected end of file, 4 not implemented |

After an error the Python process keeps running and the next call works
normally.

### Previous interface

The previous interface is kept for compatibility:

* `pyprolet.Atlantida().compute(config, station, latitude, ...)` returns a
  dictionary; `Atlantida.waves_frame(result)` turns it into a DataFrame;
* `pyprolet.Prolet().proc(filini, filnam, station, lat, lon, height, initim,
  dlit, step, ocnout, kod, grw)` and `.result()` (`filini` and `filnam[1:]`
  are not used): the prediction with the
  columns `date_time`, `tide`, `tide+body`, `ocean`. The name `tide+body` is
  historical: the column holds the solid Earth tide;
* low-level modules: `atlantida.core(...)` (12 arguments, as in 2024),
  `atlantida.compute(...)`; `mprolet.routines.prolet(...)` (13 arguments),
  `mprolet.routines.last_error()` → `(code, message)`, results in
  `mprolet.inout.date_time` and `mprolet.inout.prdata`.

## 7. The atlantida.conf file

Eight lines; only the leading fields of each line matter:

```text
1 1 1 1 1 1 1 1 1 0 1 0 0 0 1 1 1 1 0 0
Y Y Y
G L DY MN
FES2014
IASP91
P
0.0 0.0 0.0 0.0 0.0 0.0
0.0 3.94
```

| Line | Contents |
| --- | --- |
| 1 | 20 wave flags (1: compute) in the order `M2 O1 K1 P1 Q1 K2 N2 S2 J1 MF 2N2 PHI1 PI1 SIG1 T2 L2 S1 R2 M1 OO1` |
| 2 | three `Y`/`N` flags: ocean loading (OCEAN_LOAD), wave groups in `PROLET.GRW` (ROWS), latitude dependent delta-factors (LAT_DEP) |
| 3 | component (`G`, `T`, `2`…`9`), space, phases (`L` local, `G` Greenwich), space, `D` + `Y`/`N` (dissipation), space, `M` + `Y`/`N` (mass conservation correction); the character positions are fixed: 1, 3, 6, 9 |
| 4 | ocean model |
| 5 | Earth model |
| 6 | `P` station, `G` grid |
| 7 | grid: `LAT_START LAT_FIN LAT_STEP LON_START LON_FIN LON_STEP` (zeros for a station) |
| 8 | frequency band of the groups `F1 F2`, cycles/day (read when the groups are on) |

The example above equals the defaults of `pyprolet` and `AtlantidaConfig()`.

## 8. Output files

### `OCEAN_LOAD.txt` (ATLANTIDA, station)

```text
# ATLANTIDA ocean loading
# station zven  latitude 55.700000  longitude 36.758000  altitude 194
# ocean model FES2014, Earth model IASP91, gravity (G), parameters "G L DY MN"
# phases: local (degrees); amplitudes: nm/s^2
# wave  component        amplitude      phase
M2      total                4.0317     0.9053
M2      load                 2.2721   351.1802
M2      attraction           1.8329    12.9922
```

`total` is the total effect, `load` the deformation due to the load,
`attraction` the attraction of the water masses. For displacements and
strains only `total` is given.

### `GRID_<wave>.txt` (ATLANTIDA, grid)

A header followed by the lines `latitude longitude amplitude phase` (total
effect).

### `PROLET.GRW` (ATLANTIDA → PROLET)

```text

C***
  276
TIDALPARAM=  0.000000  0.000140   1.00000    0.0000 M0S0
TIDALPARAM=  0.000141  0.000148   1.16036    0.0000 186
...
TIDALPARAM=  3.790000  3.940000   1.03976    0.0000 M4

C**********
   14
  M2           4.0317    0.9053
  O1           1.4308  132.3921
...
```

* The first part holds the groups: after `C***` the number of groups, then
  the lines `TIDALPARAM= freq_from freq_to delta-factor phase_shift name`
  (frequencies in cycles/day, shift in degrees).
* The second part (if the ocean loading is on): after `C**********` the
  number of waves and the lines `wave amplitude phase`.

### `RESULTS.DAT` (PROLET, prediction)

A text file in the ETERNA format:

* a line with the date and time of the run;
* a description of the computation and its parameters;
* the wave groups and the ocean waves;
* the data start marker `77777777`;
* lines `YYYYMMDD HHMMSS total solid_Earth ocean` (one value with
  `--no-ocean`);
* the end markers `99999999` and `88888888`.

### `RESULTS.PRN` (PROLET, protocol)

Station parameters, geodetic and astronomical constants, the delta-factors
and main waves of the groups, warnings (for example about the end of the
`Delta_T.dat` table). If PROLET fails, this file is kept and the incomplete
`RESULTS.DAT` is deleted.

## 9. Data directory

```text
data/
  FES2014/          ocean model coefficients: FES2014_<wave>_CS_Pn1120.txt and _SS_
  DELTAFACTR/       load delta-factors per degree (PREM, IASP91, AK135)
  DELTA_LAT/        wave group tables (<model>_koef*.txt), frequences.txt,
                    latitude dependent delta-factors LLR_*_01DEG_ALL.txt
  common/           PROLET data: Delta_T.dat (TDT − UTC), WAVE-F.LST / WAVE-B.LST
                    (tidal potential development)
```

The data directory holds only the files the programs read. Files of the
original suite that are not used (GUI resources, help files, old tables,
about 430 MB) are in `old_code/unused_data/`.

**Adding an ocean model.** Put the files into a subdirectory named after the
model:

```text
<data>/<MODEL>/<PREFIX>_<WAVE>_CS_Pn<N>.txt
<data>/<MODEL>/<PREFIX>_<WAVE>_SS_Pn<N>.txt
```

* The prefix is the model name, except `SCW` for SCW80.
* `N` is the degree of the expansion: 1120 for FES2012/FES2014, 720 for the
  others.
* `<WAVE>` is the wave name, except `PHI` for PHI1 and `SGI` for SIG1.
* The `CS` file holds the cosine coefficient blocks A and B, the `SS` file
  the sine blocks. Every line starts with the degree `n` followed by `n + 1`
  coefficients.

**The `Delta_T.dat` table** (the time scale correction ΔT, called
"TDT − UTC" in the program, in seconds) shipped with the package ends in
June 2017. Later dates use the last value (68.80 s), and a warning is written
to `RESULTS.PRN`. ΔT has changed by a fraction of a second since then, so the
effect on the prediction is small. The table can be extended with lines
`year month day value` at the end of the file (after the line
`C*****************`).

## 10. Programs build/atlantida and build/prolet

Built by `make`; they repeat the interface of the original programs and are
used by the regression tests.

```text
build/atlantida CONFIG DATA_DIR/ OUTPUT_DIR STATION LAT LON ALT YEAR MONTH DAY STEP_MIN DAYS \
                [--threads N] [--quiet] [--emulate-original-bugs]

build/prolet --name STATION --latitude LAT --longitude LON --height ALT \
             --year Y --month M --day D --unknown HOUR --dlit DAYS --step MIN \
             --ocnout Y|N --code KOD --grw PROLET.GRW --common DATA_DIR/common/
```

* `ALT` of `atlantida` is an integer.
* `--unknown` of `prolet` (the name comes from the original) is the start hour.
* `--code`: 0 gravity, 2…9 as in the table of components.
* `prolet` writes its results to the current directory.
* `--wave` of `prolet` is the GRW name written to `RESULTS.PRN`; the options
  `--ini`, `--ocean`, `--seamer`, `--messages` are accepted for compatibility
  with old scripts and ignored.
* An invalid `--step` is an error (exit status 1).
* Exit status: 0 success, 1 error, 2 invalid arguments.

## 11. Errors and their causes

| Message | Cause and remedy |
| --- | --- |
| `cannot open …/<MODEL>/…_CS_Pn….txt` | the ocean model files are missing; only FES2014 is included |
| `no delta-factors for component …` | invalid combination of component, Earth model and dissipation (see the table in section 4) |
| `latitude dependent delta-factors exist only for PREM and IASP91` | `--lat-dep` with AK135; use `--no-lat-dep` |
| `latitude for <model> must be >= …` | the station is outside the model area |
| `nothing to compute: OCEAN_LOAD or ROWS must be Y` | both the groups and the loading are off |
| `option ROWS is not available for the tilt (T) component` / `wave groups … not available for the tilt T` | `T` needs `--no-groups`; for a tilt prediction use the components 5 and 6 |
| `the grid is available for the components G and 2 only` | the grid is not supported for other components |
| `NO WAVES to compute` | none of the selected waves is in the model or in the frequency band |
| `step: a divisor of 1440 minutes …`, `Invalid STEP …` | the PROLET step must divide a day or be a multiple of it |
| `-EOF- at reading File PROLET.GRW` | the file is truncated or has no ocean part while the prediction is requested with `--ocean` |
| `Invalid wave name … in the ocean loading` | unknown wave in the ocean part of `PROLET.GRW` |
| `Cannot open file RESULTS.DAT for writing` | no write permission in the output directory |

## 12. Limitations

* Bit-for-bit agreement with the original is guaranteed only on x86-64
  (80-bit `long double`) and with `-ffp-contract=off`; `-ffast-math` must not
  be used.
* Sign: `total`, `body`, `ocean` are the effect on gravity (plus is an
  increase). The correction of a measurement has the opposite sign. The pole
  tide is not included.
* The prediction starts at a whole hour; the step divides a day or is a
  multiple of a day.
* The component `T` gives no `PROLET.GRW`; the grid is for G and 2 only.
* The component is not written to `PROLET.GRW`; when `prolet` is run on its
  own, it has to be given correctly.
* The station name in PROLET is at most 12 characters long.
