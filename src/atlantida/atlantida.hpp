// ATLANTIDA: ocean tide loading effects at a station (or on a grid) from
// spherical-harmonic ocean tide models, plus latitude dependent delta-factors
// for the PROLET tidal prediction (file PROLET.GRW).
//
// Authors of the method and of the original program: Boyarsky, Spiridonov.
// This is a restructured version of src/atlantida.cpp (kept in
// old_code/python_port_2024).  Numerical results are bit-for-bit identical to
// the original for every configuration the original could handle; see
// tests/regression.
#pragma once

#include <array>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace atlantida {

// All computations are carried out in extended precision, as in the original
// (unnormalised associated Legendre functions up to degree 1120 overflow
// double precision).
using real = long double;

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

struct Station {
    std::string name;
    real latitude = 0;   // degrees, north positive
    real longitude = 0;  // degrees, east positive, -180..180
    int altitude = 0;    // metres
};

// Only used for validation of the "ROWS" (PROLET.GRW) part, as originally.
struct Period {
    int year = 2000, month = 1, day = 1;
    float step_minutes = 60.f;
    float days = 1.f;
};

struct Options {
    bool verbose = true;  // progress and configuration echo on stdout
    int threads = 0;      // 0 = hardware concurrency
    // Reproduce two defects of the original program, for regression tests
    // only: the delta-factor tables of the components G and T (without
    // LAT_DEP) were read with a wrong format, and the PREM tidal group tables
    // were replaced by the IASP91 ones (uninitialised variables in delta()).
    bool emulate_original_bugs = false;
};

// One amplitude/phase pair of a wave, e.g. {"sum", 4.03, 0.91}.
struct Component {
    std::string name;
    real amplitude;
    real phase;  // degrees
};

struct WaveResult {
    std::string name;  // M2, O1, ...
    int species;       // 0 long period, 1 diurnal, 2 semidiurnal
    std::vector<Component> components;
};

struct GridNode {
    real latitude, longitude, amplitude, phase;
};

struct GridResult {
    std::string wave;
    std::vector<GridNode> nodes;  // rows from north to south, west to east
};

struct Result {
    std::vector<WaveResult> waves;  // POINT mode, ocean loading
    std::vector<GridResult> grids;  // GRID mode
    std::vector<std::string> files; // files written to the output directory
};

// Checks of the date/step/duration of a PROLET run (done by the original only
// when PROLET.GRW is produced).
void validate_period(const Period& period);

// Runs the computation described by the configuration file.
//  config_path - atlantida.conf (see README.md for the format)
//  data_dir    - directory with DELTA_LAT/, DELTAFACTR/, FES2014/ ...
//  output_dir  - where PROLET.GRW and the reports are written
Result run(const std::string& config_path, const std::string& data_dir,
           const std::string& output_dir, const Station& station,
           const Period& period, const Options& options = {});

}  // namespace atlantida
