# ATLANTIDA + PROLET

**English** · [Русский](README.ru.md)

Ocean tide loading at a station and Earth tide prediction.

* **ATLANTIDA** (C++) computes the effect of ocean tides on gravity,
  displacements, tilts and strains by spherical harmonic synthesis of ocean
  tide models (FES2014 and others) with the delta-factors of Earth models
  (PREM, IASP91, AK135). It also builds the tidal wave groups with their
  delta-factors and writes everything to the file `PROLET.GRW`.
* **PROLET** (Fortran, based on ETERNA by H.-G. Wenzel) predicts the tide
  from `PROLET.GRW`: solid Earth tide plus ocean loading.

Both programs are available as the `pyprolet` command and as Python functions.

## Installation

Requires x86-64, g++ (C++17), gfortran, Python ≥ 3.12.

```sh
pip install .
```

The data (about 1 GB, ocean model FES2014) is installed with the package.

## Quick start

```sh
pyprolet predict --lat 55.7 --lon 36.758 --height 194 --station zven \
                 --start 2013-06-29 --days 2 --step 30 -o out --csv out/tide.csv
```

```python
import pyprolet

res = pyprolet.predict(latitude=55.7, longitude=36.758, height=194,
                       start="2013-06-29", days=2, step=30, output="out")
res.load.waves     # ocean loading per wave (amplitude, phase)
res.tide.data      # prediction: time, total, body, ocean
```

## Documentation

* [User guide](docs/en/user-guide.md): installation, the `pyprolet` command,
  Python API, parameters, file formats, data, errors.
* [Developer guide](docs/en/developer-guide.md): code structure,
  reproducibility, tests, how to make changes.
* [Changes from the original](docs/en/changes.md): fixed bugs, new
  features, performance.

## Authors and history

ATLANTIDA was started by Boyarsky and further developed by Spiridonov.
PROLET is based on ETERNA by H.-G. Wenzel. Python modules were added in
2024; the code was then completely refactored, keeping the results (bit for
bit, except for two fixed bugs). The sources of the previous versions are
kept in `old_code/`.

## License

Mozilla Public License 2.0, see [LICENSE](LICENSE).
