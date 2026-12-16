// Orchestration: configuration checks, PROLET.GRW, ocean loading per wave
// (in parallel), reports.
#include "atlantida.hpp"

#include <math.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <exception>
#include <map>
#include <mutex>
#include <thread>

#include "internal.hpp"

namespace atlantida {

namespace {

// ---------------------------------------------------------------- phases

// Point results of one wave, computed exactly as in the original (CONST2 = 1).
struct PointValues {
    real grw_amplitude = 0, grw_phase = 0;  // the two numbers of PROLET.GRW
    std::vector<Component> components;
};

PointValues finish_point(char comp, char phase_ref, Sums s, real XONDE, real latitude,
                         real longitude) {
    const real CONST2 = 1.0;
    real &FUNCC = s.fc, &FUNCS = s.fs, &FUNCC_A = s.fc_a, &FUNCS_A = s.fs_a;
    real &FUNCC_SN = s.fc_sn, &FUNCS_SN = s.fs_sn, &FUNCC_A_SN = s.fc_a_sn, &FUNCS_A_SN = s.fs_a_sn;
    real &FUNCC_EW = s.fc_ew, &FUNCS_EW = s.fs_ew, &FUNCC_A_EW = s.fc_a_ew, &FUNCS_A_EW = s.fs_a_ew;
    real AMPL = 0, AMPL_A = 0, AMPL_SUM = 0, FAZ = 0, FAZ_A = 0, FAZ_SUM = 0, FAZG;
    real AMPL_SN, AMPL_A_SN, AMPL_SUM_SN, FAZ_SN, FAZ_A_SN, FAZ_SUM_SN;
    real AMPL_EW, AMPL_A_EW, AMPL_SUM_EW, FAZ_EW, FAZ_A_EW, FAZ_SUM_EW;
    PointValues out;

    if (comp == 'G') {
        FUNCC = FUNCC * 10.0;
        FUNCS = FUNCS * 10.0;
        FUNCC_A = FUNCC_A * CONST;
        FUNCS_A = FUNCS_A * CONST;
        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS) * CONST2;
        AMPL_A = sqrtl(FUNCC_A * FUNCC_A + FUNCS_A * FUNCS_A) * CONST2;
        AMPL_SUM = sqrtl((FUNCC_A + FUNCC) * (FUNCC_A + FUNCC) + (FUNCS_A + FUNCS) * (FUNCS_A + FUNCS)) * CONST2;

        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;
        if (XONDE == 1 && latitude < 0.0) FAZ = FAZ - 180.0;
        FAZ = 180.0 - FAZ;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ > 360.0) FAZ = FAZ - 360.0;
        if (phase_ref == 'L') FAZ = FAZ - XONDE * longitude;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;

        FAZ_A = atan2l(FUNCS_A, FUNCC_A) * 180.0 / PI;
        if (XONDE == 1 && latitude < 0.0) FAZ_A = FAZ_A - 180.0;
        FAZ_A = 180.0 - FAZ_A;
        if (FAZ_A < 0.0) FAZ_A = FAZ_A + 360.0;
        if (FAZ_A > 360.0) FAZ_A = FAZ_A - 360.0;
        if (phase_ref == 'L') FAZ_A = FAZ_A - XONDE * longitude;
        if (FAZ_A < 0.0) FAZ_A = FAZ_A + 360.0;
        if (FAZ_A < 0.0) FAZ_A = FAZ_A + 360.0;

        FAZ_SUM = atan2l((FUNCS_A + FUNCS), (FUNCC_A + FUNCC)) * 180.0 / PI;
        if (XONDE == 1 && latitude < 0.0) FAZ_SUM = FAZ_SUM - 180.0;
        FAZ_SUM = 180.0 - FAZ_SUM;
        if (phase_ref == 'L') FAZ_SUM = FAZ_SUM - XONDE * longitude;
        if (FAZ_SUM < 0.0) FAZ_SUM = FAZ_SUM + 360.0;
        if (FAZ_SUM < 0.0) FAZ_SUM = FAZ_SUM + 360.0;

        // PROLET.GRW holds 10*AMPL_SUM; the same scale is used in the report
        out.grw_amplitude = 10.0 * AMPL_SUM;
        out.grw_phase = FAZ_SUM;
        out.components = {{"total", 10.0 * AMPL_SUM, FAZ_SUM},
                          {"load", 10.0 * AMPL, FAZ},
                          {"attraction", 10.0 * AMPL_A, FAZ_A}};
        return out;
    }

    if (comp == '2' || comp == '3' || comp == '4') {
        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS) * CONST2;
        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;
        FAZG = FAZ;
        FAZ = FAZ - 180.0;  // upward
        if (XONDE == 1 && latitude < 0.0) FAZ = FAZ - 180.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ > 360.0) FAZ = FAZ - 360.0;
        if (phase_ref == 'L') FAZ = -FAZ - XONDE * longitude;
        if (phase_ref == 'G') FAZ = FAZG;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0) FAZ = FAZ + 360.0;
        out.grw_amplitude = AMPL;
        out.grw_phase = FAZ;
        out.components = {{"total", AMPL, FAZ}};
        return out;
    }

    if (comp == '7' || comp == '8' || comp == '9') {
        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS);
        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;
        FAZG = FAZ;
        if (XONDE == 1 && latitude < 0.0) FAZ = FAZ - 180.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ > 360.0) FAZ = FAZ - 360.0;
        if (phase_ref == 'L') FAZ = -FAZ - XONDE * longitude;
        if (phase_ref == 'G') FAZ = FAZG;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ < 0) FAZ = FAZ + 360.0;
        out.grw_amplitude = AMPL;
        out.grw_phase = FAZ;
        out.components = {{"total", AMPL, FAZ}};
        return out;
    }

    // tilt components
    const real GELMERT = 978032.7 * (1.0 + 0.0053024 * sin(latitude * PI / 180.0) * sin(latitude * PI / 180.0) + 0.0000058 * sin(2.0 * latitude * PI / 180.0) * sin(2.0 * latitude * PI / 180.0));
    const bool tilt = comp == 'T';
    if (comp == '5' || tilt) {
        FUNCC_SN = FUNCC_SN * 10.0;
        FUNCS_SN = FUNCS_SN * 10.0;
        FUNCC_A_SN = FUNCC_A_SN * CONST * 2.0;
        FUNCS_A_SN = FUNCS_A_SN * CONST * 2.0;
        AMPL_SN = sqrtl(FUNCC_SN * FUNCC_SN + FUNCS_SN * FUNCS_SN) * CONST2;
        AMPL_A_SN = sqrtl(FUNCC_A_SN * FUNCC_A_SN + FUNCS_A_SN * FUNCS_A_SN) * CONST2;
        AMPL_SUM_SN = sqrtl((FUNCC_A_SN + FUNCC_SN) * (FUNCC_A_SN + FUNCC_SN) + (FUNCS_A_SN + FUNCS_SN) * (FUNCS_A_SN + FUNCS_SN)) * CONST2;
        AMPL_SN = AMPL_SN * 1.0E+9 / GELMERT;
        AMPL_A_SN = AMPL_A_SN * 1.0E+9 / GELMERT;
        AMPL_SUM_SN = AMPL_SUM_SN * 1.0E+9 / GELMERT;
        // the original treated the southern hemisphere differently for the
        // component 5 and for T
        const bool south = !tilt && XONDE == 1 && latitude < 0.0;
        FAZ_SN = atan2l(FUNCS_SN, FUNCC_SN) * 180.0 / PI;
        if (south) FAZ_SN = FAZ_SN - 180.0;
        if (phase_ref == 'L') FAZ_SN = -FAZ_SN - XONDE * longitude;
        if (FAZ_SN < 0.0) FAZ_SN = FAZ_SN + 360.0;

        FAZ_A_SN = atan2l(FUNCS_A_SN, FUNCC_A_SN) * 180.0 / PI;
        if (south) FAZ_A_SN = FAZ_A_SN - 180.0;
        if (phase_ref == 'L') FAZ_A_SN = -FAZ_A_SN - XONDE * longitude;
        if (FAZ_A_SN < 0.0) FAZ_A_SN = FAZ_A_SN + 360.0;

        if (tilt)
            FAZ_SUM_SN = atan2l((FUNCS_A_SN + FUNCS_SN), (FUNCC_A_SN + FUNCC_SN)) * 180.0 / PI;
        else
            FAZ_SUM_SN = atan2l((FUNCS_A_SN + FUNCS_SN), (FUNCC_A_SN + FUNCC_SN)) * 180.0 / PI - 180.0;
        if (south) FAZ_SUM_SN = FAZ_SUM_SN - 180.0;
        if (phase_ref == 'L') FAZ_SUM_SN = -FAZ_SUM_SN - XONDE * longitude;
        if (FAZ_SUM_SN < 0.0) FAZ_SUM_SN = FAZ_SUM_SN + 360.0;

        if (!tilt) {
            AMPL = AMPL_SUM_SN / 1000.0;
            FAZ = FAZ_SUM_SN;
            if (FAZ < 0.0) FAZ = FAZ + 360.0;
            if (FAZ < 0) FAZ = FAZ + 360.0;
            out.grw_amplitude = AMPL;
            out.grw_phase = FAZ;
        }
        const char* p = tilt ? "SN_" : "";
        out.components.push_back({std::string(p) + "total", AMPL_SUM_SN / 1000.0, FAZ_SUM_SN});
        out.components.push_back({std::string(p) + "load", AMPL_SN / 1000.0, FAZ_SN});
        out.components.push_back({std::string(p) + "attraction", AMPL_A_SN / 1000.0, FAZ_A_SN});
    }
    if (comp == '6' || tilt) {
        FUNCC_EW = FUNCC_EW * 10.0;
        FUNCS_EW = FUNCS_EW * 10.0;
        FUNCC_A_EW = FUNCC_A_EW * CONST * 2.0;
        FUNCS_A_EW = FUNCS_A_EW * CONST * 2.0;
        AMPL_EW = sqrtl(FUNCC_EW * FUNCC_EW + FUNCS_EW * FUNCS_EW) * CONST2;
        AMPL_A_EW = sqrtl(FUNCC_A_EW * FUNCC_A_EW + FUNCS_A_EW * FUNCS_A_EW) * CONST2;
        AMPL_SUM_EW = sqrtl((FUNCC_A_EW + FUNCC_EW) * (FUNCC_A_EW + FUNCC_EW) + (FUNCS_A_EW + FUNCS_EW) * (FUNCS_A_EW + FUNCS_EW)) * CONST2;
        AMPL_EW = AMPL_EW * 1.0E+9 / GELMERT;
        AMPL_A_EW = AMPL_A_EW * 1.0E+9 / GELMERT;
        AMPL_SUM_EW = AMPL_SUM_EW * 1.0E+9 / GELMERT;
        const bool south = !tilt && XONDE == 1 && latitude < 0.0;
        FAZ_EW = atan2l(FUNCS_EW, FUNCC_EW) * 180.0 / PI;
        if (south) FAZ_EW = FAZ_EW - 180.0;
        if (phase_ref == 'L') FAZ_EW = -FAZ_EW - XONDE * longitude;
        if (FAZ_EW < 0.0) FAZ_EW = FAZ_EW + 360.0;

        FAZ_A_EW = atan2l(FUNCS_A_EW, FUNCC_A_EW) * 180.0 / PI;
        if (south) FAZ_A_EW = FAZ_A_EW - 180.0;
        if (phase_ref == 'L') FAZ_A_EW = -FAZ_A_EW - XONDE * longitude;
        if (FAZ_A_EW < 0.0) FAZ_A_EW = FAZ_A_EW + 360.0;

        if (tilt)
            FAZ_SUM_EW = atan2l((FUNCS_A_EW + FUNCS_EW), (FUNCC_A_EW + FUNCC_EW)) * 180.0 / PI;
        else
            FAZ_SUM_EW = atan2l((FUNCS_A_EW + FUNCS_EW), (FUNCC_A_EW + FUNCC_EW)) * 180.0 / PI - 180.0;
        if (south) FAZ_SUM_EW = FAZ_SUM_EW - 180.0;
        if (phase_ref == 'L') FAZ_SUM_EW = -FAZ_SUM_EW - XONDE * longitude;
        if (FAZ_SUM_EW < 0.0) FAZ_SUM_EW = FAZ_SUM_EW + 360.0;

        if (!tilt) {
            AMPL = AMPL_SUM_EW / 1000.0;
            FAZ = FAZ_SUM_EW;
            if (FAZ < 0.0) FAZ = FAZ + 360.0;
            if (FAZ < 0) FAZ = FAZ + 360.0;
            out.grw_amplitude = AMPL;
            out.grw_phase = FAZ;
        }
        const char* p = tilt ? "EW_" : "";
        out.components.push_back({std::string(p) + "total", AMPL_SUM_EW / 1000.0, FAZ_SUM_EW});
        out.components.push_back({std::string(p) + "load", AMPL_EW / 1000.0, FAZ_EW});
        out.components.push_back({std::string(p) + "attraction", AMPL_A_EW / 1000.0, FAZ_A_EW});
    }
    return out;
}

// Grid phases (GRID mode of the original; components G and 2 only).
GridNode finish_grid(char comp, char phase_ref, Sums s, real XONDE, real latitude, real longitude) {
    const real CONST2 = 1.0;
    real AMPL = 0, FAZ = 0;
    real &FC = s.fc, &FS = s.fs, &FC_A = s.fc_a, &FS_A = s.fs_a;
    if (comp == 'G') {
        FC = FC * 10.0;
        FS = FS * 10.0;
        FC_A = FC_A * CONST;
        FS_A = FS_A * CONST;
        AMPL = sqrtl((FC + FC_A) * (FC + FC_A) + (FS + FS_A) * (FS + FS_A));
        FAZ = atan2l(FS + FS_A, FC + FC_A) * 180.0 / PI;
        if (XONDE == 1 && latitude < 0.0) FAZ = FAZ - 180.0;
        if (XONDE == 0 && latitude <= 90 && latitude >= 35.2666666) FAZ = FAZ - 180.0;
        if (XONDE == 0 && latitude >= -90 && latitude <= -35.2666666) FAZ = FAZ - 180.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        FAZ = 180.0 - FAZ;
        if (phase_ref == 'L') FAZ = FAZ - XONDE * longitude;
        if (FAZ > 360.0) FAZ = FAZ - 360.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        AMPL = 10.0 * AMPL;  // the scale of PROLET.GRW
    } else {
        AMPL = sqrtl(FC * FC + FS * FS) * CONST2;
        FAZ = atan2l(FS, FC) * 180.0 / PI;
        if (XONDE == 1 && latitude < 0.0) FAZ = FAZ - 180.0;
        if (XONDE == 0 && latitude <= 90 && latitude >= 35.2666666) FAZ = FAZ - 180.0;
        if (XONDE == 0 && latitude >= -90 && latitude <= -35.2666666) FAZ = FAZ - 180.0;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
        if (FAZ > 360.0) FAZ = FAZ - 360.0;
        if (phase_ref == 'L') FAZ = -FAZ - XONDE * longitude;
        if (FAZ < 0.0) FAZ = FAZ + 360.0;
    }
    return {latitude, longitude, AMPL, FAZ};
}

// The number format of PROLET.GRW: three independent tests as in the original
// (a NaN prints nothing, a negative number gets four spaces).
void append_grw_number(std::string& s, real v) {
    char buf[64];
    if (v < 10) { std::snprintf(buf, sizeof buf, "    %3.4Lf", v); s += buf; }
    if (v >= 10 && v < 100) { std::snprintf(buf, sizeof buf, "   %3.4Lf", v); s += buf; }
    if (v >= 100) { std::snprintf(buf, sizeof buf, "  %3.4Lf", v); s += buf; }
}

// ---------------------------------------------------------------- helpers

int thread_count(const Options& o, size_t jobs) {
    int n = o.threads > 0 ? o.threads : int(std::thread::hardware_concurrency());
    if (n <= 0) n = 1;
    return int(std::min<size_t>(size_t(n), std::max<size_t>(jobs, 1)));
}

// Runs f(0..count-1) on a small pool of threads; rethrows the first error.
template <class F>
void parallel_for(size_t count, int threads, F f) {
    std::atomic<size_t> next{0};
    std::exception_ptr error;
    std::mutex m;
    auto worker = [&] {
        for (;;) {
            const size_t i = next++;
            if (i >= count) return;
            try {
                f(i);
            } catch (...) {
                std::lock_guard<std::mutex> lock(m);
                if (!error) error = std::current_exception();
                next = count;
            }
        }
    };
    if (threads <= 1) {
        worker();
    } else {
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    if (error) std::rethrow_exception(error);
}

void write_file(const fs::path& path, const std::string& text) {
    File f = open_file(path, "w");
    if (std::fwrite(text.data(), 1, text.size(), f.get()) != text.size())
        throw Error("cannot write " + path.string());
}

const char* component_title(char c) {
    switch (c) {
        case 'G': return "gravity (G)";
        case 'T': return "tilt (T): SN and EW";
        case '2': return "vertical displacement (2)";
        case '3': return "horizontal displacement SN (3)";
        case '4': return "horizontal displacement EW (4)";
        case '5': return "tilt SN (5)";
        case '6': return "tilt EW (6)";
        case '7': return "strain (7)";
        case '8': return "strain (8)";
        case '9': return "strain (9)";
    }
    return "?";
}

// Units of the amplitudes: those of PROLET.GRW and of the PROLET prediction.
const char* component_units(char c) {
    switch (c) {
        case 'G': return "nm/s^2";
        case '2': case '3': case '4': return "mm";
        case 'T': case '5': case '6': return "nrad";
        default: return "nanostrain";
    }
}

}  // namespace

// ---------------------------------------------------------------- run

void validate_period(const Period& p) {
    if (p.day <= 0 || p.day > 31) throw Error("DAY is not valid");
    if (p.month <= 0 || p.month > 12) throw Error("MONTH is not valid");
    if (p.year < 1000 || p.year >= 9999) throw Error("YEAR is not valid");
    if (p.step_minutes < 0 || p.step_minutes > 8640) throw Error("0 < STEP <= 8640 minutes");
    if (p.step_minutes > p.days * 24 * 60) throw Error("STEP > NDAYS*24*60");
    if (p.days < 0 || p.days > 9800) throw Error("0 < N_DAYS <= 9800");
}

Result run(const std::string& config_path, const std::string& data_dir,
           const std::string& output_dir, const Station& station, const Period& period,
           const Options& options) {
    Config cfg = read_config(config_path);
    cfg.emulate_original_bugs = options.emulate_original_bugs;
    const fs::path data(data_dir);
    const fs::path out(output_dir.empty() ? "." : output_dir);
    const OceanModelInfo& model = ocean_model_info(cfg.ocean);
    const int n = model.degree;
    const char comp = cfg.component();
    const char phase_ref = cfg.phase_ref();
    const bool ocean = cfg.ocean_load == 'Y';
    auto say = [&](const std::string& s) {
        if (options.verbose) std::printf("%s\n", s.c_str()), std::fflush(stdout);
    };

    real latitude = station.latitude;
    const real longitude = station.longitude;
    if (latitude == 0.0) latitude = 0.0001;
    if (latitude == 90.0) latitude = 89.9999;
    if (latitude == -90.0) latitude = -89.9999;
    if (longitude > 180.0 || longitude < -180.0) throw Error("LONGITUDE is not valid");
    if (latitude > 90.0 || latitude < -90.0) throw Error("LATITUDE is not valid");
    if (station.altitude < -9000 || station.altitude > 9000) throw Error("ALTITUDE is not valid");

    // waves: requested, inside the PROLET.GRW band
    std::array<bool, NWAVES> wanted = cfg.waves;
    float freq1 = cfg.freq1, freq2 = cfg.freq2;
    const bool groups = cfg.rows_rows && !cfg.grid;
    if (groups) {
        validate_period(period);
        widen_band(cfg, data, freq1, freq2);
        const auto freq = wave_frequencies(data);
        for (int i = 0; i < NWAVES; ++i) {
            if (wanted[i] && (freq[i] < freq1 || freq[i] > freq2)) {
                say(std::string("The ocean model wave ") + WAVES[i].name +
                    " is outside the rows frequency band and is excluded.");
                wanted[i] = false;
            }
        }
    }
    std::vector<int> waves;  // waves to compute
    for (int i = 0; i < NWAVES; ++i) {
        if (!wanted[i]) continue;
        if (!model.has[i]) {
            say(std::string("Wave ") + WAVES[i].name + " is not available in " + model.title +
                ", skipped.");
            continue;
        }
        waves.push_back(i);
    }
    if (ocean && waves.empty()) throw Error("NO WAVES to compute");

    const real lat_check = cfg.grid ? std::min(latitude, cfg.g.lat_start) : latitude;
    if (lat_check < model.min_latitude)
        throw Error("latitude for " + std::string(model.title) + " must be >= " +
                    std::to_string(double(model.min_latitude)));
    if (model.max_latitude < 90 &&
        std::max(latitude, cfg.grid ? cfg.g.lat_fin : latitude) > model.max_latitude)
        throw Error("latitude for " + std::string(model.title) + " must be <= " +
                    std::to_string(double(model.max_latitude)));

    say(std::string("Ocean model ") + model.title + ", Earth model " + earth_model_name(cfg.earth) +
        ", " + component_title(comp) + ", station " + station.name);

    fs::create_directories(out);
    Result result;

    // ---- PROLET.GRW: tidal groups
    std::string grw;
    if (groups) write_tidal_groups(grw, cfg, data, float(latitude), freq1, freq2);

    // ---- delta-factors of degrees, one table per species
    std::map<int, DegreeFactors> factors;
    auto factors_for = [&](int species, real lat) {
        return cfg.lat_dep ? lat_dependent_factors(cfg, data, species, lat, n)
                           : read_degree_factors(cfg, data, species, n);
    };

    if (ocean && !cfg.grid) {
        for (int w : waves) {
            const int sp = WAVES[w].species;
            if (!factors.count(sp)) factors[sp] = factors_for(sp, latitude);
        }
        const real teta = 90.0 - latitude;
        const real lambda = longitude < 0.0 ? 360.0 + longitude : longitude;
        const Legendre L = legendre(legendre_family(comp), cosl(teta * PI / 180.),
                                    sinl(teta * PI / 180.), n);
        const LonTable lon = lon_table(lambda, n);

        std::vector<PointValues> values(waves.size());
        const int threads = thread_count(options, waves.size());
        say("Ocean loading: " + std::to_string(waves.size()) + " waves, " +
            std::to_string(threads) + " threads ...");
        parallel_for(waves.size(), threads, [&](size_t j) {
            const int w = waves[j];
            const Coefficients c = read_coefficients(data, model, w, cfg.mass_correction());
            const Sums s = synthesize(comp, c, L, lon, factors.at(WAVES[w].species), n);
            values[j] = finish_point(comp, phase_ref, s, real(WAVES[w].species), latitude,
                                     longitude);
        });

        if (cfg.rows_rows && comp != 'T') {
            char line[64];
            std::snprintf(line, sizeof line, "\nC**********\n   %d\n", int(waves.size()));
            grw += line;
            for (size_t j = 0; j < waves.size(); ++j) {
                grw += WAVES[waves[j]].label;
                append_grw_number(grw, values[j].grw_amplitude);
                append_grw_number(grw, values[j].grw_phase);
                grw += '\n';
            }
        }

        // report
        std::string rep;
        char line[256];
        std::snprintf(line, sizeof line,
                      "# ATLANTIDA ocean loading\n# station %s  latitude %.6Lf  longitude %.6Lf  altitude %d\n",
                      station.name.c_str(), station.latitude, station.longitude, station.altitude);
        rep += line;
        rep += std::string("# ocean model ") + model.title + ", Earth model " +
               earth_model_name(cfg.earth) + ", " + component_title(comp) + ", parameters \"" +
               cfg.params + "\"\n";
        rep += std::string("# phases: ") + (phase_ref == 'L' ? "local" : "Greenwich") +
               " (degrees); amplitudes: " + component_units(comp) + "\n";
        rep += "# wave  component        amplitude      phase\n";
        for (size_t j = 0; j < waves.size(); ++j) {
            WaveResult wr{WAVES[waves[j]].name, WAVES[waves[j]].species, values[j].components};
            for (const auto& c : wr.components) {
                std::snprintf(line, sizeof line, "%-6s  %-14s %12.4Lf %10.4Lf\n", wr.name.c_str(),
                              c.name.c_str(), c.amplitude, c.phase);
                rep += line;
            }
            result.waves.push_back(std::move(wr));
        }
        write_file(out / "OCEAN_LOAD.txt", rep);
        result.files.push_back("OCEAN_LOAD.txt");
    }

    if (groups || (cfg.rows_rows && ocean && !cfg.grid)) {
        write_file(out / "PROLET.GRW", grw);
        result.files.insert(result.files.begin(), "PROLET.GRW");
    }

    // ---- GRID
    if (cfg.grid && ocean) {
        if (comp != 'G' && comp != '2')
            throw Error("GRID is available for the components G and 2 only");
        const GridSpec& g = cfg.g;
        // the grid uses the Legendre functions of G and 2 only (as the original)
        if (comp != 'G' && comp != '2')
            throw Error("the grid is available for the components G and 2 only");
        if (g.lon_start > 180 || g.lon_start < -180) throw Error("LongStart is not valid");
        if (g.lon_fin > 180 || g.lon_fin < -180) throw Error("LongFin is not valid");
        if (g.lat_start > 90 || g.lat_start < -90) throw Error("LatStart is not valid");
        if (g.lat_fin > 90 || g.lat_fin < -90) throw Error("LatFin is not valid");
        if (g.lon_start >= g.lon_fin) throw Error("LongStart >= LongFin");
        if (g.lat_start >= g.lat_fin) throw Error("LatStart >= LatFin");
        if (g.lat_step <= 0 || g.lon_step <= 0) throw Error("grid steps must be positive");
        if ((g.lat_fin - g.lat_start) <= g.lat_step) throw Error("step by latitude is too large");
        if ((g.lon_fin - g.lon_start) <= g.lon_step) throw Error("step by longitude is too large");
        const int nlon = int(floorl((g.lon_fin - g.lon_start) / g.lon_step));
        const int nlat = int(floorl((g.lat_fin - g.lat_start) / g.lat_step));
        const real lon0 = g.lon_start < 0 ? g.lon_start + 360.0 : g.lon_start;

        // longitudes: by repeated addition, as in the original
        std::vector<real> lambdas(nlon + 1), lons(nlon + 1);
        {
            real lambda = lon0, lo = lon0;
            for (int j = 0; j <= nlon; ++j) {
                lambdas[j] = lambda;
                lons[j] = lo;
                lambda = lambda + g.lon_step;
                lo = lo + g.lon_step;
                if (lo > 180.0) lo = lo - 360.0;
            }
        }
        std::vector<LonTable> lon_tables(nlon + 1);
        std::vector<real> tetas(nlat + 1), lats(nlat + 1);
        {
            real teta = 90.0 - g.lat_fin, lat = g.lat_fin;
            for (int l = 0; l <= nlat; ++l) {
                tetas[l] = teta;
                lats[l] = lat;
                teta = teta + g.lat_step;
                lat = lat - g.lat_step;
            }
        }
        const int threads = thread_count(options, size_t(nlat + 1));
        parallel_for(size_t(nlon + 1), threads, [&](size_t j) { lon_tables[j] = lon_table(lambdas[j], n); });

        for (int w : waves) {
            say(std::string("Grid: wave ") + WAVES[w].name + " ...");
            const int sp = WAVES[w].species;
            const Coefficients c = read_coefficients(data, model, w, cfg.mass_correction());
            DegreeFactors common;
            if (!cfg.lat_dep) common = read_degree_factors(cfg, data, sp, n);
            GridResult gr{WAVES[w].name, std::vector<GridNode>(size_t(nlat + 1) * (nlon + 1))};
            parallel_for(size_t(nlat + 1), threads, [&](size_t l) {
                const DegreeFactors f = cfg.lat_dep ? lat_dependent_factors(cfg, data, sp, lats[l], n) : DegreeFactors{};
                const Legendre L = legendre('A', cosl(tetas[l] * PI / 180.), sinl(tetas[l] * PI / 180.), n);
                for (int j = 0; j <= nlon; ++j) {
                    const Sums s = synthesize(comp, c, L, lon_tables[j], cfg.lat_dep ? f : common, n);
                    gr.nodes[l * (nlon + 1) + j] = finish_grid(comp, phase_ref, s, real(sp), lats[l], lons[j]);
                }
            });
            std::string text = std::string("# ATLANTIDA grid, wave ") + WAVES[w].name + ", " +
                               component_title(comp) + ", ocean model " + model.title +
                               ", Earth model " + earth_model_name(cfg.earth) +
                               "\n# phases: " + (phase_ref == 'L' ? "local" : "Greenwich") +
                               " (degrees); amplitudes: " + component_units(comp) +
                               "\n# latitude   longitude   amplitude      phase\n";
            char line[128];
            for (const auto& node : gr.nodes) {
                std::snprintf(line, sizeof line, "%10.4Lf %11.4Lf %11.4Lf %10.4Lf\n", node.latitude,
                              node.longitude, node.amplitude, node.phase);
                text += line;
            }
            const std::string name = std::string("GRID_") + WAVES[w].name + ".txt";
            write_file(out / name, text);
            result.files.push_back(name);
            result.grids.push_back(std::move(gr));
        }
    }
    say("done.");
    return result;
}

}  // namespace atlantida
