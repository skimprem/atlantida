// Internal declarations shared by the translation units of atlantida.
#pragma once

#include <array>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "atlantida.hpp"

namespace atlantida {

namespace fs = std::filesystem;

// The original declared `long double PI = 3.14159...` with a *double* literal,
// so PI is the double-precision value widened to long double.  Kept as is,
// otherwise the results would change in the last digits.
constexpr real PI = 3.14159265358979323846264338327950288419716939937510582097494459230;
constexpr real CONST = 0.430680029588666;  // 2*PI*G*rho, mcGal/mm

// ---------------------------------------------------------------- tables

enum class OceanModel { CSR3, CSR4, NAO99b, FES95, FES2012, FES2014, SCW80 };
enum class EarthModel { PREM, IASP91, AK135 };

constexpr int NWAVES = 20;

struct WaveInfo {
    const char* name;      // name in the reports
    const char* file_tag;  // name in the coefficient file names
    const char* label;     // wave label in PROLET.GRW (11 characters)
    int species;           // "XONDE" of the original: 0, 1 or 2
};

// Order of the waves in atlantida.conf and in frequences.txt.
extern const std::array<WaveInfo, NWAVES> WAVES;

struct OceanModelInfo {
    OceanModel id;
    const char* title;
    const char* dir;
    const char* prefix;
    int degree;                    // maximal degree of the expansion
    std::array<bool, NWAVES> has;  // waves available in the model
    real min_latitude, max_latitude;
};

const OceanModelInfo& ocean_model_info(OceanModel m);
const char* earth_model_name(EarthModel m);

// ---------------------------------------------------------------- config

struct GridSpec {
    real lat_start = 0, lat_fin = 0, lat_step = 0;
    real lon_start = 0, lon_fin = 0, lon_step = 0;
};

struct Config {
    std::array<bool, NWAVES> waves{};
    char ocean_load = 'N', rows = 'N', lat_dep_flag = 'N';
    std::string params;  // e.g. "G L DY MN": component, phase reference,
                         // dissipation (index 5), mass correction (index 8)
    OceanModel ocean = OceanModel::FES2014;
    EarthModel earth = EarthModel::IASP91;
    bool grid = false;
    GridSpec g;
    float freq1 = 0, freq2 = 0;  // band of the PROLET.GRW groups, cycles/day

    // derived flags, as computed by the original
    bool lat_dep = false;
    bool rows_rows = false;
    bool emulate_original_bugs = false;  // see Options

    char param(size_t i) const { return i < params.size() ? params[i] : '\0'; }
    char component() const { return param(0); }
    char phase_ref() const { return param(2); }
    bool dissipation() const { return param(5) == 'Y'; }
    bool mass_correction() const { return param(8) == 'Y'; }
};

Config read_config(const std::string& path);

// ---------------------------------------------------------------- text I/O

// Whole-file reader that yields whitespace separated numbers exactly like a
// sequence of fscanf("%d") / fscanf("%Lf") calls, but several times faster.
class TokenReader {
public:
    explicit TokenReader(const fs::path& path);
    real real_value();    // fscanf("%Lf")
    float float_value();  // fscanf("%f")
    long int_value();     // fscanf("%d")
    std::string word();   // next whitespace delimited word
    bool at_end();
    const fs::path& path() const { return path_; }

private:
    fs::path path_;
    std::string buf_;
    const char* pos_;
    [[noreturn]] void fail(const char* what) const;
};

struct FileCloser {
    void operator()(std::FILE* f) const {
        if (f) std::fclose(f);
    }
};
using File = std::unique_ptr<std::FILE, FileCloser>;
File open_file(const fs::path& path, const char* mode);
// strtold with a fast exact path (see textio.cpp); same result bits.
long double parse_real(const char* text);

// ---------------------------------------------------------------- triangle

// Lower triangular (i >= k) table, element (i, k) for 0 <= k <= i <= n.
// Elements above the diagonal read as zero.
class Triangle {
public:
    Triangle() = default;
    explicit Triangle(int n) : n_(n), v_(size_t(n + 1) * (n + 2) / 2, 0.0L) {}
    real& at(int i, int k) { return v_[size_t(i) * (i + 1) / 2 + k]; }
    real operator()(int i, int k) const {
        return k > i ? 0.0L : v_[size_t(i) * (i + 1) / 2 + k];
    }
    int n() const { return n_; }

private:
    int n_ = -1;
    std::vector<real> v_;
};

// ---------------------------------------------------------------- delta

// Delta-factors (load Love numbers combination) for each degree 0..n.
struct DegreeFactors {
    std::vector<real> df;   // DF
    std::vector<real> df1;  // DF1 (components 7, 8, 9 only)
};

DegreeFactors read_degree_factors(const Config& cfg, const fs::path& data,
                                  int species, int n);
DegreeFactors lat_dependent_factors(const Config& cfg, const fs::path& data,
                                    int species, real latitude, int n);

// Widens the PROLET.GRW band to whole wave groups (DELTA_LAT/*_koef.txt).
void widen_band(const Config& cfg, const fs::path& data, float& freq1, float& freq2);
// Frequencies (cycles/day) of the 20 waves (DELTA_LAT/frequences.txt).
std::array<float, NWAVES> wave_frequencies(const fs::path& data);
// Appends the TIDALPARAM part of PROLET.GRW (former function delta()).
void write_tidal_groups(std::string& grw, const Config& cfg, const fs::path& data,
                        float latitude, float freq_start, float freq_fin);

// ---------------------------------------------------------------- loading

// Associated Legendre functions at one colatitude, the two recursions of the
// original: family 'A' for components G, 2..6, T and family 'B' for 7, 8, 9.
struct Legendre {
    real t = 0, st = 0;  // cos and sin of the colatitude
    Triangle p;          // P(i, k), i = 0..n+1
};
Legendre legendre(char family, real t, real st, int n);
char legendre_family(char component);

struct Coefficients {
    Triangle ac, as, bc, bs;  // ANKC, ANKS, BNKC, BNKS
};
Coefficients read_coefficients(const fs::path& data, const OceanModelInfo& m,
                               int wave, bool mass_correction);

// cos(k*lambda), sin(k*lambda), k = 0..n, evaluated exactly as the original.
struct LonTable {
    std::vector<real> c, s;
};
LonTable lon_table(real lambda_deg, int n);

// Raw sums of the spherical harmonic synthesis.
struct Sums {
    real fc = 0, fs = 0, fc_a = 0, fs_a = 0;              // G, 2, 3, 4, 7, 8, 9
    real fc_sn = 0, fs_sn = 0, fc_a_sn = 0, fs_a_sn = 0;  // 5, T
    real fc_ew = 0, fs_ew = 0, fc_a_ew = 0, fs_a_ew = 0;  // 6, T
};
Sums synthesize(char component, const Coefficients& c, const Legendre& L,
                const LonTable& lon, const DegreeFactors& f, int n);

}  // namespace atlantida
