"""Regression scenarios shared by the reference generator and the test runner.

Every case describes one run of ``atlantida`` (ocean loading + delta-factors,
writes PROLET.GRW) followed, when ``prolet`` is set, by one run of ``prolet``
(tidal prediction from that GRW file, writes RESULTS.DAT).

The reference outputs in ``reference/<case>/`` were produced by the *original*
(pre-refactoring) programs kept in ``old_code/python_port_2024``.
"""

ALL_WAVES = "1 1 1 1 1 1 1 1 1 0 1 0 0 0 1 1 1 1 0 0"

STATION = dict(name="zven", lat=55.700, lon=36.758, alt=194)
SOUTH = dict(name="sant", lat=-33.450, lon=-70.660, alt=520)


def conf(params, earth="IASP91", lat_dep="N", ocean_load="Y", rows="Y",
         waves=ALL_WAVES, band="0.000000 3.940000", ocean="FES2014"):
    return "\n".join([
        waves,
        f"{ocean_load} {rows} {lat_dep}",
        params,
        ocean,
        earth,
        "P",
        "0.0000 0.0000 0.0000 0.0000 0.0000 0.0000",
        band,
    ]) + "\n"


def case(name, conf_text, station=STATION, kod=0, ocnout="Y",
         date=(2013, 6, 29), days=1.0, step=10.0, prolet=True):
    return dict(name=name, conf=conf_text, station=station, kod=kod,
                ocnout=ocnout, date=date, days=days, step=step, prolet=prolet)


CASES = [
    # the scenario from test/run.sh (latitude-dependent delta-factors)
    case("g_iasp_latdep", conf("G L DY MN", lat_dep="Y"), days=2.0, step=1.0),
    case("g_prem_latdep", conf("G L DY MN", earth="PREM", lat_dep="Y")),
    case("g_iasp", conf("G L DY MN")),
    case("g_prem_greenwich_mascor_south",
         conf("G G DY MY", earth="PREM"), station=SOUTH),
    case("g_prem_nodissip", conf("G L DN MN", earth="PREM")),
    case("g_ak135", conf("G L DY MN", earth="AK135")),
    case("g_iasp_band", conf("G L DY MN", band="0.700000 2.200000")),
    case("g_iasp_body_only", conf("G L DY MN"), ocnout="N"),
    case("rows_only", conf("G L DY MN", ocean_load="N")),
    case("v2_iasp", conf("2 L DY MN"), kod=2),
    case("v2_iasp_nodissip", conf("2 L DN MN"), kod=2),
    case("v2_prem_south_greenwich", conf("2 G DY MN", earth="PREM"),
         station=SOUTH, kod=2),
    case("v3_prem", conf("3 L DY MN", earth="PREM"), kod=3),
    case("v4_iasp_two_waves",
         conf("4 L DY MN", waves="1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"),
         kod=4),
    case("v5_iasp", conf("5 L DY MN"), kod=5),
    case("v6_prem_south", conf("6 L DY MN", earth="PREM"), station=SOUTH,
         kod=6),
    # kod 7..9: the original prolet crashes (reads an empty scratch file),
    # so only the atlantida part has a reference.
    case("v7_iasp", conf("7 L DY MN"), prolet=False),
    case("v8_iasp", conf("8 L DY MN"), prolet=False),
    case("v9_iasp_south", conf("9 L DY MN"), station=SOUTH, prolet=False),
]
