// Command line program, same arguments as the original:
//   atlantida CONFIG DATA_DIR OUTPUT_DIR STATION LATITUDE LONGITUDE ALTITUDE
//             YEAR MONTH DAY STEP_MIN DAYS [--threads N] [--quiet]
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "atlantida.hpp"

#ifdef _WIN32
#include <filesystem>
#include <windows.h>
#include <shellapi.h>
#endif

namespace {

// Arguments in UTF-8, as run() expects them.  On Windows argv is in the ANSI
// code page, while std::filesystem::path takes char strings as UTF-8.
std::vector<std::string> arguments(int argc, char* argv[]) {
#ifdef _WIN32
    int n = 0;
    if (wchar_t** w = CommandLineToArgvW(GetCommandLineW(), &n)) {
        std::vector<std::string> args;
        for (int i = 0; i < n; ++i) args.push_back(std::filesystem::path(w[i]).string());
        LocalFree(w);
        return args;
    }
#endif
    return std::vector<std::string>(argv, argv + argc);
}

void usage() {
    std::fprintf(stderr,
                 "usage: atlantida CONFIG DATA_DIR OUTPUT_DIR STATION LATITUDE LONGITUDE ALTITUDE\n"
                 "                 YEAR MONTH DAY STEP_MIN DAYS [--threads N] [--quiet]\n"
                 "                 [--emulate-original-bugs]  (regression tests only)\n"
                 "Writes PROLET.GRW and OCEAN_LOAD.txt (or GRID_<wave>.txt) to OUTPUT_DIR.\n");
}

// Numbers are checked: the original took "abc" for 0 (atoi, strtold).
long double to_real(const std::string& text, const char* what) {
    char* end = nullptr;
    const long double x = std::strtold(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0')
        throw atlantida::Error(std::string(what) + " is not a number: " + text);
    return x;
}

double to_double(const std::string& text, const char* what) {
    char* end = nullptr;
    const double x = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0')
        throw atlantida::Error(std::string(what) + " is not a number: " + text);
    return x;
}

int to_int(const std::string& text, const char* what) {
    char* end = nullptr;
    const long x = std::strtol(text.c_str(), &end, 10);
    if (end == text.c_str() || *end != '\0')
        throw atlantida::Error(std::string(what) + " is not an integer: " + text);
    return int(x);
}

}  // namespace

int main(int argc, char* argv[]) {
    std::vector<std::string> pos;
    std::string threads = "0";
    atlantida::Options options;
    const std::vector<std::string> args = arguments(argc, argv);
    for (size_t i = 1; i < args.size(); ++i) {
        if (args[i] == "--quiet") options.verbose = false;
        else if (args[i] == "--emulate-original-bugs") options.emulate_original_bugs = true;
        else if (args[i] == "--threads" && i + 1 < args.size()) threads = args[++i];
        else if (args[i] == "-h" || args[i] == "--help") return usage(), 0;
        else pos.push_back(args[i]);
    }
    if (pos.size() != 12) return usage(), 2;

    try {
        options.threads = to_int(threads, "--threads");
        atlantida::Station st;
        st.name = pos[3];
        st.latitude = to_real(pos[4], "LATITUDE");
        st.longitude = to_real(pos[5], "LONGITUDE");
        st.altitude = to_int(pos[6], "ALTITUDE");
        atlantida::Period period;
        period.year = to_int(pos[7], "YEAR");
        period.month = to_int(pos[8], "MONTH");
        period.day = to_int(pos[9], "DAY");
        period.step_minutes = float(to_double(pos[10], "STEP_MIN"));
        period.days = float(to_double(pos[11], "DAYS"));
        if (st.latitude < -90 || st.latitude > 90)
            throw atlantida::Error("LATITUDE must be within -90..90");
        atlantida::run(pos[0], pos[1], pos[2], st, period, options);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "atlantida: %s\n", e.what());
        return 1;
    }
    return 0;
}
