#include "population.h"

#include <array>
#include <cmath>
#include <pybind11/numpy.h>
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

Population make_population(const py::array_t<double>& x, const py::array_t<double>& v,
                           const py::array_t<double>& weights) {
    if (x.ndim() != 1 || weights.ndim() != 1) {
        throw py::value_error("x and weights must be one-dimensional");
    }
    const bool empty_v = v.ndim() == 1 && v.size() == 0;
    if (!empty_v && (v.ndim() != 2 || v.shape(1) != 3)) {
        throw py::value_error("v must have shape (N, 3)");
    }
    const auto count = x.shape(0);
    if (v.shape(0) != count || weights.shape(0) != count) {
        throw py::value_error("x, v, and weights must contain the same number of particles");
    }

    Population population;
    if (count == 0) {
        return population;
    }

    const auto positions = x.unchecked<1>();
    const auto velocities = v.unchecked<2>();
    const auto particle_weights = weights.unchecked<1>();
    population.particles.reserve(count);
    for (py::ssize_t i = 0; i < count; ++i) {
        const double weight = particle_weights(i);
        if (!std::isfinite(weight) || weight < 0.0) {
            throw py::value_error("weights must be finite and nonnegative");
        }
        Particle particle{positions(i), {velocities(i, 0), velocities(i, 1), velocities(i, 2)}};
        population.particles.push_back({particle, weight});
    }
    return population;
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

    py::class_<Population>(module, "Population")
        .def(py::init(&make_population), py::arg("x"), py::arg("v"), py::arg("weights"))
        .def("__len__", [](const Population& p) { return p.particles.size(); })
        .def_property_readonly("x", [](const Population& p) {
            py::list values;
            for (const auto& ion : p.particles) {
                values.append(ion.particle.x);
            }
            return values;
        })
        .def_property_readonly("v", [](const Population& p) {
            py::list values;
            for (const auto& ion : p.particles) {
                values.append(components(ion.particle.v));
            }
            return values;
        })
        .def_property_readonly("weights", [](const Population& p) {
            py::list values;
            for (const auto& ion : p.particles) {
                values.append(ion.weight);
            }
            return values;
        });

    module.def("push_population", &push_population, py::arg("population"), py::arg("fields"),
               py::arg("step"), "Return the population after one step in shared fields.");
}
