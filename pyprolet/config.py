"""Parameters of ATLANTIDA (the file atlantida.conf) as a Python object.

    cfg = AtlantidaConfig.read("atlantida.conf")     # or AtlantidaConfig()
    cfg = cfg.replace(ocean_model="FES2014", waves=["M2", "S2", "K1", "O1"])
    cfg.write("my.conf")

File format (see docs/en/user-guide.md, section 7):

    1 1 1 1 1 1 1 1 1 0 1 0 0 0 1 1 1 1 0 0   flags of the 20 waves (WAVES)
    Y Y Y                                     OCEAN_LOAD ROWS LAT_DEP
    G L DY MN                                 component, phases, dissipation, mass corr.
    FES2014                                   ocean model
    IASP91                                    Earth model
    P                                         P point, G grid
    0.0 0.0 0.0 0.0 0.0 0.0                   grid
    0.000000 3.940000                         frequency band of the groups, cycles/day
"""
from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from pathlib import Path

__all__ = ["AtlantidaConfig", "WAVES", "OCEAN_MODELS", "EARTH_MODELS", "COMPONENTS"]

# the order of the flags in atlantida.conf (src/atlantida/tables.cpp)
WAVES = ("M2", "O1", "K1", "P1", "Q1", "K2", "N2", "S2", "J1", "MF",
         "2N2", "PHI1", "PI1", "SIG1", "T2", "L2", "S1", "R2", "M1", "OO1")

# name in atlantida.conf -> prefix recognised by atlantida
OCEAN_MODELS = ("CSR3", "CSR4", "NAO99b", "FES95", "FES2012", "FES2014", "SCW80")
_OCEAN_PREFIX = {"CSR3": "CSR3", "CSR4": "CSR4", "NAO99b": "NAO99b", "NAOb": "NAO99b",
                 "FES95": "FES95", "FES2012": "FES2012", "FES2014": "FES2014",
                 "SCW8": "SCW80"}
EARTH_MODELS = ("PREM", "IASP91", "AK135")
_EARTH_PREFIX = {"PR": "PREM", "IA": "IASP91", "AK": "AK135"}

# G gravity, T tilt (SN and EW), 2 vertical, 3 SN, 4 EW displacement,
# 5 SN, 6 EW tilt, 7 8 9 strain
COMPONENTS = ("G", "T", "2", "3", "4", "5", "6", "7", "8", "9")

_DEFAULT_WAVES = ("M2", "O1", "K1", "P1", "Q1", "K2", "N2", "S2", "J1", "2N2",
                  "T2", "L2", "S1", "R2")


def _yn(value: bool) -> str:
    return "Y" if value else "N"


def _number(x: float) -> str:
    # repr: the shortest text giving the same double; atlantida reads it as
    # long double exactly as the same text typed in the file
    return repr(float(x))


@dataclass(frozen=True)
class AtlantidaConfig:
    """Parameters of atlantida.conf (defaults: test/atlantida.conf)."""

    waves: tuple[str, ...] = _DEFAULT_WAVES
    ocean_load: bool = True          # ocean loading of every wave (OCEAN_LOAD)
    groups: bool = True              # wave groups with delta-factors in PROLET.GRW (ROWS)
    lat_dep: bool = True             # latitude dependent delta-factors (G only)
    component: str = "G"
    phases: str = "local"            # "local" (L) or "greenwich" (G)
    dissipation: bool = True
    mass_correction: bool = False
    ocean_model: str = "FES2014"
    earth_model: str = "IASP91"
    grid: tuple[float, float, float, float, float, float] | None = None
    band: tuple[float, float] = (0.0, 3.94)

    def __post_init__(self):
        waves = []
        for w in self.waves:
            name = str(w).strip().upper()
            if name == "FI1":
                name = "PHI1"
            if name not in WAVES:
                raise ValueError(f"unknown wave {w!r} (known: {', '.join(WAVES)})")
            if name not in waves:
                waves.append(name)
        if not waves:
            raise ValueError("no waves selected")
        object.__setattr__(self, "waves", tuple(w for w in WAVES if w in waves))

        comp = str(self.component).strip().upper()
        if comp == "0":
            comp = "G"
        if comp not in COMPONENTS:
            raise ValueError(f"unknown component {self.component!r} "
                             f"(G, T or 2..9)")
        object.__setattr__(self, "component", comp)

        phases = str(self.phases).strip().lower()
        phases = {"l": "local", "g": "greenwich"}.get(phases, phases)
        if phases not in ("local", "greenwich"):
            raise ValueError(f"phases must be 'local' or 'greenwich', not {self.phases!r}")
        object.__setattr__(self, "phases", phases)

        model = _match(self.ocean_model, OCEAN_MODELS + tuple(_OCEAN_PREFIX), "ocean model")
        object.__setattr__(self, "ocean_model", _OCEAN_PREFIX.get(model, model))
        model = _match(self.earth_model, EARTH_MODELS, "Earth model")
        object.__setattr__(self, "earth_model", model)

        if self.grid is not None:
            if self.component not in ("G", "2"):
                raise ValueError("the grid is available for the components G and 2 only")
            grid = tuple(float(x) for x in self.grid)
            if len(grid) != 6:
                raise ValueError("grid: LAT_START LAT_FIN LAT_STEP LON_START LON_FIN LON_STEP")
            object.__setattr__(self, "grid", grid)
        band = tuple(float(x) for x in self.band)
        if len(band) != 2 or not 0 <= band[0] < band[1]:
            raise ValueError("band: 0 <= FREQ1 < FREQ2 (cycles/day)")
        object.__setattr__(self, "band", band)

        if not (self.ocean_load or self.groups):
            raise ValueError("nothing to compute: ocean_load or groups must be on")
        if self.component == "T" and self.groups:
            raise ValueError("wave groups (PROLET.GRW) are not available for the tilt T; "
                             "use the components 5 (SN) and 6 (EW)")

    # ------------------------------------------------------------------ text
    def text(self) -> str:
        """The contents of atlantida.conf."""
        grid = self.grid or (0.0,) * 6
        flags = " ".join("1" if w in self.waves else "0" for w in WAVES)
        return "\n".join([
            flags,
            f"{_yn(self.ocean_load)} {_yn(self.groups)} {_yn(self.lat_dep)}",
            f"{self.component} {self.phases[0].upper()} D{_yn(self.dissipation)} "
            f"M{_yn(self.mass_correction)}",
            self.ocean_model,
            self.earth_model,
            "G" if self.grid is not None else "P",
            " ".join(_number(x) for x in grid),
            " ".join(_number(x) for x in self.band),
        ]) + "\n"

    def write(self, path) -> Path:
        path = Path(path)
        path.write_text(self.text())
        return path

    def replace(self, **changes) -> "AtlantidaConfig":
        """A copy with some parameters changed (None values are ignored)."""
        return dataclasses.replace(self, **{k: v for k, v in changes.items() if v is not None})

    @classmethod
    def read(cls, path) -> "AtlantidaConfig":
        """Reads atlantida.conf (interpreted as atlantida does)."""
        lines = Path(path).read_text().splitlines()
        if len(lines) < 7:
            raise ValueError(f"{path}: expected at least 7 lines")
        try:
            flags = [int(x) for x in lines[0].split()[:20]]
            if len(flags) != 20:
                raise ValueError
        except ValueError:
            raise ValueError(f"{path}: line 1 must contain 20 wave flags (0/1)") from None
        yn = lines[1].split()
        if len(yn) < 3:
            raise ValueError(f"{path}: line 2 must be 'OCEAN_LOAD ROWS LAT_DEP'")
        params = lines[2]

        def param(i):
            return params[i] if i < len(params) else ""

        point = lines[5][:1]
        if point not in ("P", "G"):
            raise ValueError(f"{path}: line 6 must be P (point) or G (grid)")
        try:
            grid = tuple(float(x) for x in lines[6].split()[:6])
            band = tuple(float(x) for x in lines[7].split()[:2]) if len(lines) > 7 else (0.0, 3.94)
        except ValueError:
            raise ValueError(f"{path}: invalid numbers in lines 7-8") from None
        if len(band) != 2:
            band = (0.0, 3.94)
        return cls(
            waves=tuple(w for w, f in zip(WAVES, flags) if f == 1),
            ocean_load=yn[0] == "Y", groups=yn[1] == "Y", lat_dep=yn[2] == "Y",
            component=param(0), phases=param(2) or "?",
            dissipation=param(5) == "Y", mass_correction=param(8) == "Y",
            ocean_model=_prefix(lines[3], _OCEAN_PREFIX, "ocean model"),
            earth_model=_prefix(lines[4], _EARTH_PREFIX, "Earth model"),
            grid=grid if point == "G" else None, band=band)


def _match(value, names, what):
    text = str(value).strip()
    for name in names:
        if text.upper() == name.upper():
            return name
    raise ValueError(f"unknown {what} {value!r} (known: {', '.join(dict.fromkeys(names))})")


def _prefix(line, prefixes, what):
    for prefix, name in prefixes.items():
        if line.startswith(prefix):
            return name
    raise ValueError(f"unknown {what}: {line.strip()!r}")
