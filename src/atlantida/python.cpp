// Python module "atlantida".
//
//   atlantida.core(config, data, output, station, latitude, longitude,
//                  altitude, year, month, day, step, days) -> 0
//       the function of the original module (same arguments); writes
//       PROLET.GRW and OCEAN_LOAD.txt to `output`.
//   atlantida.compute(config, data, output=".", station="", latitude=0,
//                     longitude=0, altitude=0, year=2000, month=1, day=1,
//                     step=60, days=1, threads=0, verbose=False,
//                     emulate_original_bugs=False) -> dict
//       the same computation returning the results:
//       {"waves": [{"name", "species", "components": [{"name", "amplitude",
//         "phase"}]}], "grids": [{"wave", "nodes": [(lat, lon, ampl, phase)]}],
//         "files": [...]}
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstdlib>

#include "atlantida.hpp"

namespace py = pybind11;

namespace {

// Coordinates are taken by their decimal text (repr of a float, or a
// string), so that 55.7 means 55.7L as on the command line, not the nearest
// double.
atlantida::real to_real(const py::object& v) {
    const std::string text = py::isinstance<py::str>(v) ? v.cast<std::string>()
                                                       : py::repr(py::float_(v)).cast<std::string>();
    char* end = nullptr;
    const long double x = std::strtold(text.c_str(), &end);
    if (end == text.c_str()) throw atlantida::Error("not a number: " + text);
    return x;
}

atlantida::Result run(const std::string& config, const std::string& data,
                      const std::string& output, const std::string& station,
                      atlantida::real latitude, atlantida::real longitude, int altitude, int year, int month, int day, float step,
                      float days, int threads, bool verbose, bool emulate = false) {
    atlantida::Station st{station, latitude, longitude, altitude};
    atlantida::Period period{year, month, day, step, days};
    atlantida::Options options;
    options.threads = threads;
    options.verbose = verbose;
    options.emulate_original_bugs = emulate;
    py::gil_scoped_release release;
    return atlantida::run(config, data, output, st, period, options);
}

py::dict to_python(const atlantida::Result& r) {
    py::list waves;
    for (const auto& w : r.waves) {
        py::list comps;
        for (const auto& c : w.components)
            comps.append(py::dict(py::arg("name") = c.name,
                                  py::arg("amplitude") = double(c.amplitude),
                                  py::arg("phase") = double(c.phase)));
        waves.append(py::dict(py::arg("name") = w.name, py::arg("species") = w.species,
                              py::arg("components") = comps));
    }
    py::list grids;
    for (const auto& g : r.grids) {
        py::list nodes;
        for (const auto& n : g.nodes)
            nodes.append(py::make_tuple(double(n.latitude), double(n.longitude),
                                        double(n.amplitude), double(n.phase)));
        grids.append(py::dict(py::arg("wave") = g.wave, py::arg("nodes") = nodes));
    }
    return py::dict(py::arg("waves") = waves, py::arg("grids") = grids,
                    py::arg("files") = r.files);
}

}  // namespace

PYBIND11_MODULE(atlantida, m) {
    m.doc() = "ATLANTIDA: ocean tide loading and delta-factors for PROLET";
    py::register_exception<atlantida::Error>(m, "Error", PyExc_RuntimeError);

    m.def(
        "core",
        [](const std::string& config, const std::string& data, const std::string& output,
           const std::string& station, py::object latitude, py::object longitude, int altitude,
           int year, int month, int day, float step, float days) {
            run(config, data, output, station, to_real(latitude), to_real(longitude), altitude,
                year, month, day, step, days, 0, true);
            return 0;
        },
        "Compatible entry point of the original module: writes PROLET.GRW and "
        "OCEAN_LOAD.txt into `output`, returns 0 (raises atlantida.Error on errors).",
        py::arg("config"), py::arg("data"), py::arg("output"), py::arg("station"),
        py::arg("latitude"), py::arg("longitude"), py::arg("altitude"), py::arg("year"),
        py::arg("month"), py::arg("day"), py::arg("step"), py::arg("days"));

    m.def(
        "compute",
        [](const std::string& config, const std::string& data, const std::string& output,
           const std::string& station, py::object latitude, py::object longitude, int altitude,
           int year, int month, int day, float step, float days, int threads, bool verbose,
           bool emulate_original_bugs) {
            return to_python(run(config, data, output, station, to_real(latitude),
                                 to_real(longitude), altitude, year, month, day, step, days,
                                 threads, verbose, emulate_original_bugs));
        },
        "Runs the computation described by `config` and returns the results as a dict.",
        py::arg("config"), py::arg("data"), py::arg("output") = ".", py::arg("station") = "",
        py::arg("latitude") = py::float_(0.0), py::arg("longitude") = py::float_(0.0), py::arg("altitude") = 0,
        py::arg("year") = 2000, py::arg("month") = 1, py::arg("day") = 1,
        py::arg("step") = 60.0f, py::arg("days") = 1.0f, py::arg("threads") = 0,
        py::arg("verbose") = false, py::arg("emulate_original_bugs") = false);
}
