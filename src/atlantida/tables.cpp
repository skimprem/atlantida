// Static tables: tidal waves and ocean tide models.
#include "internal.hpp"

namespace atlantida {

// The order is the order of the wave flags in atlantida.conf.
// species ("XONDE" in the original): 2 - semidiurnal, 1 - diurnal,
// 0 - long period.  PHI and SIG1 had 0 in the original although they are
// diurnal waves; this affects only the phase reference ("L" mode) and is kept
// for compatibility.
const std::array<WaveInfo, NWAVES> WAVES = {{
    {"M2", "M2", "  M2       ", 2},
    {"O1", "O1", "  O1       ", 1},
    {"K1", "K1", "  K1       ", 1},
    {"P1", "P1", "  P1       ", 1},
    {"Q1", "Q1", "  Q1       ", 1},
    {"K2", "K2", "  K2       ", 2},
    {"N2", "N2", "  N2       ", 2},
    {"S2", "S2", "  S2       ", 2},
    {"J1", "J1", "  J1       ", 1},
    {"MF", "MF", "  MF       ", 0},
    {"2N2", "2N2", " 2N2       ", 2},
    {"PHI1", "PHI", " FI1       ", 0},
    {"PI1", "PI1", " PI1       ", 1},
    {"SIG1", "SGI", " SIG1      ", 0},
    {"T2", "T2", "  T2       ", 2},
    {"L2", "L2", "  L2       ", 2},
    {"S1", "S1", "  S1       ", 1},
    {"R2", "R2", "  R2       ", 2},
    {"M1", "M1", "  M1       ", 1},
    {"OO1", "OO1", " OO1       ", 1},
}};

namespace {

// Builds the availability mask from 1-based wave numbers.
constexpr std::array<bool, NWAVES> mask(std::initializer_list<int> waves) {
    std::array<bool, NWAVES> m{};
    for (int w : waves) m[w - 1] = true;
    return m;
}

const OceanModelInfo MODELS[] = {
    {OceanModel::CSR3, "CSR3", "CSR3", "CSR3", 720,
     mask({1, 2, 3, 4, 5, 6, 7, 8}), -78.0L, 90.0L},
    {OceanModel::CSR4, "CSR4", "CSR4", "CSR4", 720,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 19, 20}), -90.0L, 90.0L},
    {OceanModel::NAO99b, "NAO99b", "NAO99b", "NAO99b", 720,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16}), -89.75L, 89.75L},
    {OceanModel::FES95, "FES95", "FES95", "FES95", 720,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15}), -85.0L, 90.0L},
    {OceanModel::FES2012, "FES2012", "FES2012", "FES2012", 1120,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 17, 18}), -90.0L, 90.0L},
    {OceanModel::FES2014, "FES2014", "FES2014", "FES2014", 1120,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 17, 18}), -90.0L, 90.0L},
    {OceanModel::SCW80, "SCW80", "SCW80", "SCW", 720,
     mask({1, 2, 3, 4, 5, 6, 7, 8, 10}), -78.0L, 90.0L},
};

}  // namespace

const OceanModelInfo& ocean_model_info(OceanModel m) {
    for (const auto& info : MODELS)
        if (info.id == m) return info;
    throw Error("unknown ocean model");
}

const char* earth_model_name(EarthModel m) {
    switch (m) {
        case EarthModel::PREM: return "PREM";
        case EarthModel::IASP91: return "IASP91";
        case EarthModel::AK135: return "AK135";
    }
    return "?";
}

}  // namespace atlantida
