// Reading of atlantida.conf.
//
// Format (one item per line):
//   1 1 1 1 1 1 1 1 1 0 1 0 0 0 1 1 1 1 0 0   flags of the 20 waves (see WAVES)
//   Y Y Y                     OCEAN_LOAD ROWS LAT_DEP
//   G L DY MN                 component, phase reference (L local, G Greenwich),
//                             D<dissipation Y/N>, M<mass correction Y/N>
//   FES2014                   ocean model
//   IASP91                    Earth model (PREM, IASP91, AK135)
//   P                         P - point (station), G - grid
//   0 0 0 0 0 0               grid: LatStart LatFin StepLat LonStart LonFin StepLon
//   0.000000 3.940000         frequency band of PROLET.GRW groups, cycles/day
//
// The file is parsed with the same stdio calls as in the original program so
// that the interpretation of unusual files does not change.
#include <cstring>

#include "internal.hpp"

namespace atlantida {

namespace {

bool starts_with(const char* s, const char* prefix) {
    return std::strncmp(s, prefix, std::strlen(prefix)) == 0;
}

void read_line(std::FILE* f, char* buf, int size, const char* what) {
    buf[0] = '\0';
    if (!std::fgets(buf, size, f))
        throw Error(std::string("atlantida.conf: missing line '") + what + "'");
}

}  // namespace

Config read_config(const std::string& path) {
    File file = open_file(path, "r");
    std::FILE* f = file.get();
    Config c;

    int flags[NWAVES];
    if (std::fscanf(f, "%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",
                    &flags[0], &flags[1], &flags[2], &flags[3], &flags[4],
                    &flags[5], &flags[6], &flags[7], &flags[8], &flags[9],
                    &flags[10], &flags[11], &flags[12], &flags[13], &flags[14],
                    &flags[15], &flags[16], &flags[17], &flags[18],
                    &flags[19]) != NWAVES)
        throw Error("atlantida.conf: line 1 must contain 20 wave flags (0/1)");
    for (int i = 0; i < NWAVES; ++i) c.waves[i] = flags[i] == 1;

    if (std::fscanf(f, "%c %c %c\n", &c.ocean_load, &c.rows, &c.lat_dep_flag) != 3)
        throw Error("atlantida.conf: line 2 must be 'OCEAN_LOAD ROWS LAT_DEP'");

    char buf[200];
    read_line(f, buf, 100, "parameters");
    c.params = buf;
    while (!c.params.empty() && (c.params.back() == '\n' || c.params.back() == '\r'))
        c.params.pop_back();

    read_line(f, buf, 100, "ocean model");
    if (starts_with(buf, "CSR3")) c.ocean = OceanModel::CSR3;
    else if (starts_with(buf, "CSR4")) c.ocean = OceanModel::CSR4;
    // the original looked for "NAOb" and so never recognised "NAO99b"
    else if (starts_with(buf, "NAO99b") || starts_with(buf, "NAOb")) c.ocean = OceanModel::NAO99b;
    else if (starts_with(buf, "FES95")) c.ocean = OceanModel::FES95;
    else if (starts_with(buf, "FES2012")) c.ocean = OceanModel::FES2012;
    else if (starts_with(buf, "FES2014")) c.ocean = OceanModel::FES2014;
    else if (starts_with(buf, "SCW8")) c.ocean = OceanModel::SCW80;
    else throw Error(std::string("atlantida.conf: unknown ocean model: ") + buf);

    read_line(f, buf, 100, "earth model");
    if (starts_with(buf, "PR")) c.earth = EarthModel::PREM;
    else if (starts_with(buf, "IA")) c.earth = EarthModel::IASP91;
    else if (starts_with(buf, "AK")) c.earth = EarthModel::AK135;
    else throw Error(std::string("atlantida.conf: unknown Earth model: ") + buf);

    read_line(f, buf, 100, "point/grid");
    if (buf[0] == 'P') c.grid = false;
    else if (buf[0] == 'G') c.grid = true;
    else throw Error("atlantida.conf: line 6 must be P (point) or G (grid)");

    if (std::fscanf(f, "%Lf %Lf %Lf %Lf %Lf %Lf\n", &c.g.lat_start, &c.g.lat_fin,
                    &c.g.lat_step, &c.g.lon_start, &c.g.lon_fin, &c.g.lon_step) != 6)
        throw Error("atlantida.conf: line 7 must contain 6 grid numbers");

    c.lat_dep = c.lat_dep_flag == 'Y';
    c.rows_rows = c.rows == 'Y';

    const char comp = c.component();
    if (std::strchr("G23456789T", comp) == nullptr || comp == '\0')
        throw Error(std::string("atlantida.conf: unknown component '") + comp +
                    "' (expected G, T or 2..9)");
    if (c.ocean_load != 'Y' && !c.rows_rows)
        throw Error("nothing to compute: OCEAN_LOAD or ROWS must be Y");
    if (comp == 'T' && c.rows_rows)
        throw Error("option ROWS is not available for the tilt (T) component");
    if (comp != 'G') c.lat_dep = false;  // latitude dependence exists for G only

    if (c.rows_rows && !c.grid) {
        if (std::fscanf(f, "%f %f\n", &c.freq1, &c.freq2) != 2)
            throw Error("atlantida.conf: line 8 must contain the frequency band");
        if (c.freq1 >= c.freq2)
            throw Error("frequency2 must be greater than frequency1");
        if (c.freq1 < 0 || c.freq2 < 0) throw Error("frequencies must be >= 0");
    }
    return c;
}

}  // namespace atlantida
