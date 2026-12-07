#include "boris.h"

#include <array>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace pic1d;

namespace {

using Components = std::array<double, 3>;

Vec3 to_vec3(const Components& values) {
    return {values[0], values[1], values[2]};
}

Components components(const Vec3& v) {
    return {v.x, v.y, v.z};
}

}  // namespace

PYBIND11_MODULE(pic1d, module) {
    py::class_<Particle>(module, "Particle")
        .def(py::init([](double x, const Components& v) {
            return Particle{x, to_vec3(v)};
        }), py::arg("x"), py::arg("v"))
        .def_readonly("x", &Particle::x)
        .def_property_readonly("v", [](const Particle& p) { return components(p.v); });

    py::class_<Fields>(module, "Fields")
        .def(py::init([](const Components& E, const Components& B) {
            return Fields{to_vec3(E), to_vec3(B)};
        }), py::arg("E"), py::arg("B"))
        .def_property_readonly("E", [](const Fields& f) { return components(f.E); })
        .def_property_readonly("B", [](const Fields& f) { return components(f.B); });

    py::class_<Step>(module, "Step")
        .def(py::init<double, double>(), py::arg("dt"), py::arg("q_over_m"))
        .def_readonly("dt", &Step::dt)
        .def_readonly("q_over_m", &Step::q_over_m);

    module.def("boris_push", &boris_push, py::arg("particle"), py::arg("fields"),
               py::arg("step"), "Return the particle after one 1D3V Boris step.");
}
