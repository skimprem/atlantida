// Delta-factors: the tidal groups of PROLET.GRW and the load delta-factors of
// each degree used in the spherical harmonic synthesis.
//
// The arithmetic below is copied from the original program expression by
// expression, including its mixture of float, double and long double
// operands (math.h overloads: sin(float) is sinf and so on): the printed
// delta-factors depend on it in the last digit.
#include <math.h>

#include <cmath>
#include <cstring>
#include <fstream>
#include <sstream>

#include "internal.hpp"

namespace atlantida {

namespace {

// One line of a *_koef*.txt table: number, frequency band, coefficients and a
// four letter group name ('x' = padding).
struct GroupRecord {
    float fq1 = 0, fq2 = 0;
    std::vector<float> koef;
    char name[4] = {'x', 'x', 'x', 'x'};
};

std::vector<GroupRecord> read_groups(const fs::path& path, size_t max_records) {
    std::ifstream in(path);
    if (!in) throw Error("cannot open " + path.string());
    std::vector<GroupRecord> out;
    std::string line;
    while (out.size() < max_records && std::getline(in, line)) {
        std::istringstream ls(line);
        std::vector<std::string> tok;
        for (std::string t; ls >> t;) tok.push_back(t);
        if (tok.empty()) continue;
        if (tok.size() < 4 || tok.back().size() != 4)
            throw Error("unexpected line in " + path.string() + ": " + line);
        GroupRecord r;
        r.fq1 = std::strtof(tok[1].c_str(), nullptr);
        r.fq2 = std::strtof(tok[2].c_str(), nullptr);
        for (size_t i = 3; i + 1 < tok.size(); ++i)
            r.koef.push_back(std::strtof(tok[i].c_str(), nullptr));
        std::memcpy(r.name, tok.back().data(), 4);
        out.push_back(std::move(r));
    }
    return out;
}

const char* earth_file_prefix(EarthModel m) {
    // AK135 has no tables of its own: the IASP91 ones were used
    return m == EarthModel::PREM ? "PREM" : "IASP";
}

}  // namespace

// --------------------------------------------------------------------------
// Frequency band of PROLET.GRW and selection of the ocean waves.

void widen_band(const Config& cfg, const fs::path& data, float& freq1, float& freq2) {
    const fs::path path = data / "DELTA_LAT" / (std::string(earth_file_prefix(cfg.earth)) + "_koef.txt");
    const auto groups = read_groups(path, 62);
    if (groups.size() < 62) throw Error(path.string() + ": 62 lines expected");
    for (const auto& g : groups) {
        if (g.fq1 < freq2) {
            if (freq2 <= g.fq2 && freq2 > g.fq1) freq2 = g.fq2;
            if (freq1 < g.fq2 && freq1 >= g.fq1) freq1 = g.fq1;
        }
    }
}

std::array<float, NWAVES> wave_frequencies(const fs::path& data) {
    TokenReader r(data / "DELTA_LAT" / "frequences.txt");
    std::array<float, NWAVES> f{};
    for (int i = 0; i < NWAVES; ++i) {
        r.int_value();
        f[i] = r.float_value();
        r.word();
    }
    return f;
}

// --------------------------------------------------------------------------
// TIDALPARAM groups (former function delta()).

void write_tidal_groups(std::string& grw, const Config& cfg, const fs::path& data,
                        float LAT, float FREQ_START, float FREQ_FIN) {
    const char GG1 = cfg.component();
    const char* prefix = cfg.emulate_original_bugs ? "IASP" : earth_file_prefix(cfg.earth);
    std::string file;
    switch (GG1) {
        case 'G': file = "_koef_NEW.txt"; break;
        case '2': file = "_koef_NEW_H.txt"; break;
        case '3': case '4': file = "_koef_NEW_L.txt"; break;
        case '5': case '6': file = "_koef_NEW_GAMMA.txt"; break;
        case '7': case '8': case '9':
            if (cfg.earth == EarthModel::AK135)
                throw Error("components 7, 8, 9 are not available for AK135");
            // The original opened PREM_koef_NEW_H_and_L.txt, which is not in the
            // data set; the only PREM table for strain is the one without the
            // resonance (_NORES).
            file = (cfg.earth == EarthModel::PREM && !cfg.emulate_original_bugs)
                       ? "_koef_NEW_H_and_L_NORES.txt"
                       : "_koef_NEW_H_and_L.txt";
            break;
        default: throw Error("no tidal groups for this component");
    }
    const fs::path path = data / "DELTA_LAT" / (prefix + file);
    if (!fs::exists(path)) throw Error("missing data file " + path.string());
    const auto groups = read_groups(path, 276);
    if (groups.empty()) throw Error(path.string() + " is empty");

    long double TETA = 0;
    if (LAT >= 0) TETA = (90.0 - LAT) * PI / 180.0;
    if (LAT < 0) TETA = (90.0 + LAT) * PI / 180.0;
    LAT = LAT * PI / 180.0;

    const bool seven = GG1 == '7' || GG1 == '8' || GG1 == '9';
    float FREQ1[277], FREQ2[277], DLT[277] = {};
    char aa1[277], bb1[277], cc1[277], dd1[277];
    float fq1 = 0, fq2 = 0, koef = 0, koef2 = 0, koef3 = 0, h0 = 0, hpl = 0, l0 = 0, lpl = 0;
    char aa = 'x', bb = 'x', cc = 'x', dd = 'x';
    int ppp = 0;

    for (int i = 1; i <= 276; i++) {
        // the tables of components 2..9 have 274 lines; the original read past
        // the end and kept the values of the last line
        if (size_t(i) <= groups.size()) {
            const auto& g = groups[i - 1];
            const size_t need = seven ? 4 : 3;
            if (g.koef.size() < need) throw Error("too few columns in " + path.string());
            fq1 = g.fq1;
            fq2 = g.fq2;
            if (seven) {
                h0 = g.koef[0]; hpl = g.koef[1]; l0 = g.koef[2]; lpl = g.koef[3];
            } else {
                koef = g.koef[0]; koef2 = g.koef[1]; koef3 = g.koef[2];
            }
            aa = g.name[0]; bb = g.name[1]; cc = g.name[2]; dd = g.name[3];
        }
        FREQ1[i] = fq1;
        FREQ2[i] = fq2;
        aa1[i] = aa;
        bb1[i] = bb;
        cc1[i] = cc;
        dd1[i] = dd;
        if (GG1 == 'G') {
            if (i > 73)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
            if (i >= 1 && i <= 73)
                DLT[i] = koef + koef2 * (3.0 / (4.0 * sqrt(5.0))) * (3.0 - 30.0 * cos(TETA) * cos(TETA) + 35.0 * cos(TETA) * cos(TETA) * cos(TETA) * cos(TETA)) / (3.0 * cos(TETA) * cos(TETA) - 1.0) + koef3 * (2.0 / sqrt(5.0)) / (3.0 * cos(TETA) * cos(TETA) - 1.0);
        }
        if (GG1 == '2' && i <= 274) {
            if (i > 72)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
            if (i >= 1 && i <= 72 && koef > 0.4)
                DLT[i] = koef;
            if (i >= 1 && i <= 72 && koef < 0.4)
                DLT[i] = koef;
        }
        if (GG1 == '3' && i <= 274) {
            if (i >= 1 && i <= 72)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
            if (i > 72 && i <= 172 && koef > 0.04)
                DLT[i] = koef + 3.0 * koef2 * cos(TETA) * cos(TETA) - 1.25 * koef2 + 0.00061;
            if (i > 72 && i <= 172 && koef < 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
            if (i > 72 && koef > 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) + 1.5 * koef2 * sin(TETA) * sin(TETA) + 0.0024;
            if (i > 72 && koef < 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
        }
        if (GG1 == '4' && i <= 274) {
            if (i >= 1 && i <= 72)
                DLT[i] = 0.0;
            if (i > 72 && i <= 172 && koef > 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) - (1.0 / 3.0) * sqrtl(24.0 * PI / 5.0) * (-0.00022) + 0.00121 * cos(2.0 * TETA);
            if (i > 72 && i <= 172 && koef < 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
            if (i > 72 && koef > 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) + 0.0024 * cos(TETA) * cos(TETA);
            if (i > 72 && koef < 0.04)
                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
        }
        if ((GG1 == '5' || GG1 == '6') && i <= 274) {
            DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
        }
        if (GG1 == '7' && i <= 274) {
            if (i >= 1 && i <= 72 && h0 > 0.5)
                DLT[i] = 3.0 * l0 * cos(2 * LAT) + h0 * (1.5 * sin(LAT) * sin(LAT) - 0.5) + sqrtl(4.0 * PI / 5.0) * 0.0001;
            if (i >= 1 && i <= 72 && h0 < 0.5)
                DLT[i] = -sqrtl(5.0) * (l0 * (7.5 * sin(LAT) * (2.0 * cos(LAT) * cos(LAT) - sin(LAT) * sin(LAT)) + 1.5 * sin(LAT)) + h0 * (2.5 * sin(LAT) * sin(LAT) * sin(LAT) - 1.5 * sin(LAT)));
            if (i > 72 && i <= 172 && h0 > 0.5)
                DLT[i] = -4.0 * (l0 + lpl / 4.0 - (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) / 4.0 - 3.0 * lpl * cos(2.0 * LAT) + 0.00061) * sin(2.0 * LAT);
            if (i > 72 && i <= 172 && h0 < 0.5)
                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * (((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (11.0 - 45.0 * sin(LAT) * sin(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (5.0 * sin(LAT) * sin(LAT) - 1.0)) * cos(LAT));
            if (i >= 173 && i <= 271 && h0 > 0.5)
                DLT[i] = -2.0 * (l0 + lpl + 0.0024) * cos(2.0 * LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT);
            if (i >= 173 && i <= 271 && h0 < 0.5)
                DLT[i] = (3.0 * sqrtl(3.0) / 2.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (sin(LAT) * (2 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) - 3.0 * cos(LAT) * sin(2.0 * LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * sin(LAT));
            if (i > 271)
                DLT[i] = 3.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (2.0 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * cos(LAT);
            DLT[i] = fabs(DLT[i]);
        }
        if (GG1 == '8' && i <= 274) {
            if (i >= 1 && i <= 72 && h0 > 0.5)
                DLT[i] = -3.0 * l0 * sin(LAT) * sin(LAT) + h0 * (1.5 * sin(LAT) * sin(LAT) - 0.5) + sqrtl(4.0 * PI / 5.0) * 0.0001;
            if (i >= 1 && i <= 72 && h0 < 0.5)
                DLT[i] = -sqrtl(5.0) * (l0 * (-7.5 * sin(LAT) * sin(LAT) * sin(LAT) + 1.5 * sin(LAT)) + h0 * (2.5 * sin(LAT) * sin(LAT) * sin(LAT) - 1.5 * sin(LAT)));
            if (i > 72 && i <= 172 && h0 > 0.5)
                DLT[i] = 2.0 * ((-(l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) + sqrtl(24.0 * PI / 5.0) * 0.002 / 3.0 + 0.0012 * cos(2.0 * LAT) - (l0 + 3.0 * lpl * sin(LAT) * sin(LAT) - 1.25 * lpl + 0.00061) * cos(2 * LAT) - 0.00064) * tan(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * sin(LAT));
            if (i > 72 && i <= 172 && h0 < 0.5)
                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (-5.0 * sin(LAT) * sin(LAT) + 1.0 + sin(LAT) * sin(LAT) * (5.0 * sin(LAT) * sin(LAT) - 1.0 - 10.0 * cos(LAT) * cos(LAT))) / cos(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (5.0 * sin(LAT) * sin(LAT) - 1.0));
            if (i >= 173 && i <= 271 && h0 > 0.5)
                DLT[i] = -4.0 * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) + 0.0024 * sin(LAT) * sin(LAT)) + 2.0 * (l0 + lpl + 0.0024) * sin(LAT) * sin(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT);
            if (i >= 173 && i <= 271 && h0 < 0.5)
                DLT[i] = (3.0 * sqrtl(3.0) / 2.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(LAT) * (-4.0 + 2.0 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * sin(LAT));
            if (i > 271)
                DLT[i] = 3.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (-3.0 + sin(LAT) * sin(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * cos(LAT);
            DLT[i] = fabs(DLT[i]);
        }
        if (GG1 == '9' && i <= 274) {
            if (i >= 1 && i <= 72 && h0 > 0.5)
                DLT[i] = 0.0;
            if (i >= 1 && i <= 72 && h0 < 0.5)
                DLT[i] = 0.0;
            if (i > 72 && i <= 172 && h0 > 0.5)
                DLT[i] = 2.0 * (-(1.5 * lpl + 2.0 * 0.0012) * sin(2.0 * LAT) * sin(LAT) - ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) - sqrtl(24.0 * PI / 5.0) * 0.002 / 3.0 - 0.0012 * cos(2.0 * LAT) + 0.00064) / cos(LAT) - (l0 + 3.0 * lpl * sin(LAT) * sin(LAT) - 1.25 * lpl + 0.00061) * cos(2.0 * LAT) / cos(LAT));
            if (i > 72 && i <= 172 && h0 < 0.5)
                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * 10.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(2.0 * LAT);
            if (i >= 173 && i <= 271 && h0 > 0.5)
                DLT[i] = 2.0 * ((3.0 * lpl + 2.0 * 0.0024) * cos(LAT) * cos(LAT) * sin(LAT) - 2.0 * (l0 + lpl + 0.0024) * sin(LAT));
            if (i >= 173 && i <= 271 && h0 < 0.5)
                DLT[i] = 3.0 * sqrtl(3.0) * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * 2.0 * cos(2.0 * LAT);
            if (i > 271)
                DLT[i] = 6.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(2.0 * LAT);
            DLT[i] = fabs(DLT[i]);
        }

        // widening of the band to whole groups, counting of the groups
        if (FREQ1[i] <= FREQ_FIN) {
            if (FREQ_FIN <= FREQ2[i] && FREQ_FIN > FREQ1[i]) FREQ_FIN = FREQ2[i];
            if (FREQ_START < FREQ2[i] && FREQ_START >= FREQ1[i]) FREQ_START = FREQ1[i];
            if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == 'G' || i <= 274))
                ppp++;
        }
    }

    char line[256];
    grw += "\nC***\n";
    if (ppp >= 100) std::snprintf(line, sizeof line, "  %d\n", ppp);
    if (ppp < 100 && ppp >= 10) std::snprintf(line, sizeof line, "   %d\n", ppp);
    if (ppp < 10) std::snprintf(line, sizeof line, "    %d\n", ppp);
    grw += line;
    for (int i = 1; i <= 276; i++) {
        if (FREQ1[i] < FREQ_FIN && FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] &&
            (GG1 == 'G' || i <= 274)) {
            std::snprintf(line, sizeof line, "TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c",
                          FREQ1[i], FREQ2[i], DLT[i], aa1[i]);
            grw += line;
            if (bb1[i] != 'x') grw += bb1[i];
            if (cc1[i] != 'x') grw += cc1[i];
            if (dd1[i] != 'x') grw += dd1[i];
            grw += '\n';
        }
    }
}

// --------------------------------------------------------------------------
// Load delta-factors of degrees 0..n.

DegreeFactors read_degree_factors(const Config& cfg, const fs::path& data, int species, int n) {
    const char comp = cfg.component();
    const bool diss = cfg.dissipation();
    const bool prem = cfg.earth == EarthModel::PREM;
    const bool iasp = cfg.earth == EarthModel::IASP91;
    // species 0 (MF and, by the original table, PHI1 and SIG1) had no file of
    // its own; the diurnal tables are used for it now
    const bool semi = species == 2;
    std::string name;
    bool two_columns = false;
    switch (comp) {
        case 'G':
            if (!diss) {
                if (prem) name = "PREM_1s.txt";
                if (iasp) name = "IASP91_1s.txt";
            } else {
                name = std::string(prem ? "PREM" : iasp ? "IASP91" : "AK135") + (semi ? "_12h.txt" : "_24h.txt");
            }
            break;
        case '2':
            if (prem && diss) name = semi ? "PREM_12H_H.txt" : "PREM_24H_H.txt";
            if (iasp) name = !diss ? "IASP91_1S_H.txt" : semi ? "IASP91_12H_H.txt" : "IASP91_24H_H.txt";
            break;
        case '3': case '4':
            if (diss && (prem || iasp))
                name = std::string(prem ? "PREM" : "IASP91") + (semi ? "_12H_L.txt" : "_24H_L.txt");
            break;
        case 'T': case '5': case '6':
            if (prem || iasp)
                name = std::string(prem ? "PREM" : "IASP91") + (!diss ? "_1s_tay.txt" : semi ? "_12h_tay.txt" : "_24h_tay.txt");
            break;
        case '7': case '8': case '9':
            if (diss && (prem || iasp))
                name = std::string(prem ? "PREM" : "IASP") + (semi ? "_12H_DF_DF1.txt" : "_24H_DF_DF1.txt");
            two_columns = true;
            break;
    }
    if (name.empty())
        throw Error(std::string("no delta-factors for component ") + comp + ", Earth model " +
                    earth_model_name(cfg.earth) + ", dissipation " + (diss ? "Y" : "N"));

    TokenReader r(data / "DELTAFACTR" / name);
    DegreeFactors f;
    f.df.resize(n + 1);
    if (two_columns) f.df1.resize(n + 1);
    // The original chose the format by `parameters[0] < '7'`, which is false
    // for the letters G and T: their two-column tables were read with
    // "%d %Lf %Lf", i.e. shifted (the index of the next line became the third
    // number, the leading digit of the next value became an index).
    const bool misread = cfg.emulate_original_bugs && (comp == 'G' || comp == 'T');
    for (int i = 0; i <= n; i++) {
        r.int_value();
        f.df[i] = r.real_value();
        if (two_columns) f.df1[i] = r.real_value();
        else if (misread) r.real_value();
    }
    return f;
}

// Interpolation in the tables of latitude dependent delta-factors (step 0.1
// degree of colatitude).  The original passed the latitude and the result
// through the text files DELTA_LAT/LAT.txt ("%.6Lf") and DELTA_LAT/DELTA.txt
// ("%.10Le"); the same text round trips are made here in memory.
DegreeFactors lat_dependent_factors(const Config& cfg, const fs::path& data, int species,
                                    real latitude, int n) {
    std::string model;
    if (cfg.earth == EarthModel::PREM) model = "PREM";
    else if (cfg.earth == EarthModel::IASP91) model = "IASP91";
    else throw Error("latitude dependent delta-factors exist only for PREM and IASP91");
    const fs::path path = data / "DELTA_LAT" /
                          ("LLR_" + model + (species == 2 ? "_12H" : "_24H") + "_01DEG_ALL.txt");

    char text[64];
    std::snprintf(text, sizeof text, "%.6Lf", latitude);
    const long double lt = std::strtold(text, nullptr);

    // fabsl(90 - lt) in the original: identical for the northern hemisphere,
    // past the end of the table for the southern one.  The tables are
    // symmetric about the equator.
    const long double LATITUDE = 90.0 - fabsl(lt);
    const int NMAX = 1200;
    if (n > NMAX) throw Error("degree too high for " + path.string());

    const long double LAT1 = LATITUDE * 10.0;
    const int NLAT = (int)LAT1;

    TokenReader r(path);
    std::vector<long double> VALUE1(NMAX + 1), VALUE2(NMAX + 1);
    long double LAT2 = 0, LAT3 = 0;
    for (int line = 0; line < NLAT; ++line) {
        r.real_value();
        for (int i = 0; i <= NMAX; i++) r.real_value();
    }
    LAT2 = r.real_value();
    for (int i = 0; i <= NMAX; i++) VALUE1[i] = r.real_value();
    LAT3 = r.real_value();
    for (int i = 0; i <= NMAX; i++) VALUE2[i] = r.real_value();

    DegreeFactors f;
    f.df.resize(n + 1);
    for (int i = 0; i <= n; i++) {
        const long double RESULT = ((LATITUDE - LAT2) * VALUE2[i] + (LAT3 - LATITUDE) * VALUE1[i]) / 0.1;
        std::snprintf(text, sizeof text, "%.10Le", RESULT);
        f.df[i] = std::strtold(text, nullptr);
    }
    return f;
}

}  // namespace atlantida
