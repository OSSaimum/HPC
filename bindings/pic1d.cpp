#include "hybrid.h"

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

std::vector<Vec3> field_rows(const py::array_t<double>& values, const Grid1D& grid) {
    if (values.ndim() != 2 || values.shape(1) != 3 ||
        static_cast<std::size_t>(values.shape(0)) != grid.n_cells()) {
        throw py::value_error("E and B must each have shape (n_cells, 3)");
    }
    const auto rows = values.unchecked<2>();
    std::vector<Vec3> field;
    field.reserve(grid.n_cells());
    for (py::ssize_t i = 0; i < rows.shape(0); ++i) {
        field.push_back({rows(i, 0), rows(i, 1), rows(i, 2)});
    }
    return field;
}

py::list component_rows(const std::vector<Vec3>& field) {
    py::list values;
    for (const auto& value : field) {
        values.append(components(value));
    }
    return values;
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

    module.def("push_population",
               py::overload_cast<const Population&, const Fields&, const Step&>(&push_population),
               py::arg("population"), py::arg("fields"),
               py::arg("step"), "Return the population after one step in shared fields.");

    py::class_<Grid1D>(module, "Grid1D")
        .def(py::init<double, std::size_t>(), py::arg("length"), py::arg("n_cells"))
        .def_property_readonly("length", &Grid1D::length)
        .def_property_readonly("n_cells", &Grid1D::n_cells)
        .def_property_readonly("dx", &Grid1D::dx);

    py::class_<Moments>(module, "Moments")
        .def_readonly("grid", &Moments::grid)
        .def_readonly("n", &Moments::n)
        .def_property_readonly("u", [](const Moments& moments) { return component_rows(moments.u); });

    module.def("deposit_moments", &deposit_moments, py::arg("population"), py::arg("grid"),
               "Deposit ion density and bulk velocity on a periodic grid using CIC.");

    py::class_<YeeFields>(module, "YeeFields")
        .def(py::init([](const Grid1D& grid, const py::array_t<double>& E,
                         const py::array_t<double>& B) {
            return YeeFields(grid, field_rows(E, grid), field_rows(B, grid));
        }), py::arg("grid"), py::arg("E"), py::arg("B"))
        .def_readonly("grid", &YeeFields::grid)
        .def_property_readonly("E", [](const YeeFields& fields) { return component_rows(fields.E); })
        .def_property_readonly("B", [](const YeeFields& fields) { return component_rows(fields.B); });

    module.def("gather_fields", &gather_fields, py::arg("fields"), py::arg("x"),
               "Interpolate the staggered fields to a periodic particle position.");
    module.def("push_population",
               py::overload_cast<const Population&, const YeeFields&, const Step&>(&push_population),
               py::arg("population"), py::arg("fields"), py::arg("step"),
               "Return the population after a Boris step in midpoint-sampled Yee fields.");

    py::class_<OhmParams>(module, "OhmParams")
        .def(py::init<>())
        .def_readwrite("te", &OhmParams::te)
        .def_readwrite("eta", &OhmParams::eta)
        .def_readwrite("nu", &OhmParams::nu)
        .def_readwrite("n_floor", &OhmParams::n_floor);

    module.def("faraday", &faraday, py::arg("fields"), py::arg("dt"),
               "Advance the magnetic field using the supplied electric field.");
    module.def("current", [](const YeeFields& fields) { return component_rows(current(fields)); },
               py::arg("fields"), "Return the nodal current from Ampere's law.");
    module.def("ohms_law", &ohms_law, py::arg("fields"), py::arg("moments"), py::arg("params"),
               "Diagnose the electric field from magnetic fields and ion moments.");

    py::class_<StepParams>(module, "StepParams")
        .def(py::init<Step, OhmParams>(), py::arg("ion_step"), py::arg("ohm"))
        .def_readonly("ion_step", &StepParams::ion_step)
        .def_readonly("ohm", &StepParams::ohm);

    py::class_<HybridState>(module, "HybridState")
        .def_readonly("ions", &HybridState::ions)
        .def_readonly("fields", &HybridState::fields)
        .def_readonly("moments", &HybridState::moments);

    py::class_<Prediction>(module, "Prediction")
        .def_readonly("ions", &Prediction::ions)
        .def_readonly("fields", &Prediction::fields)
        .def_readonly("moments", &Prediction::moments);

    module.def("init_state", &init_state, py::arg("ions"), py::arg("fields"), py::arg("params"),
               "Deposit the ions and diagnose the initial electric field from Ohm's law.");
    module.def("predictor1", &predictor1, py::arg("state"), py::arg("params"));
    module.def("predictor2", &predictor2, py::arg("state"), py::arg("first"), py::arg("params"));
    module.def("corrector", &corrector, py::arg("state"), py::arg("second"), py::arg("params"));
    module.def("advance", &advance, py::arg("state"), py::arg("params"),
               "Advance one coupled timestep using two predictions and a field correction.");
}
