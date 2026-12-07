#include "fields.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace pic1d {

YeeFields::YeeFields(const Grid1D& grid, std::vector<Vec3> E, std::vector<Vec3> B)
    : grid(grid), E(std::move(E)), B(std::move(B)) {
    if (this->E.size() != grid.n_cells() || this->B.size() != grid.n_cells()) {
        throw std::invalid_argument("E and B must each have one row per grid cell");
    }
}

YeeFields faraday(const YeeFields& fields, double dt) {
    YeeFields advanced = fields;
    const auto& grid = fields.grid;
    const double dt_over_dx = dt / grid.dx();

    for (std::size_t i = 0; i < grid.n_cells(); ++i) {
        const auto next = grid.next_node(i);
        advanced.B[i].y += dt_over_dx * (fields.E[next].z - fields.E[i].z);
        advanced.B[i].z -= dt_over_dx * (fields.E[next].y - fields.E[i].y);
    }
    return advanced;
}

std::vector<Vec3> current(const YeeFields& fields) {
    const auto& grid = fields.grid;
    std::vector<Vec3> j(grid.n_cells());
    for (std::size_t i = 0; i < grid.n_cells(); ++i) {
        const auto prev = grid.previous_node(i);
        const double d_by = (fields.B[i].y - fields.B[prev].y) / grid.dx();
        const double d_bz = (fields.B[i].z - fields.B[prev].z) / grid.dx();
        j[i] = {0.0, -d_bz, d_by};
    }
    return j;
}

YeeFields ohms_law(const YeeFields& fields, const Moments& moments, const OhmParams& params) {
    const auto& grid = fields.grid;
    const auto count = grid.n_cells();
    if (grid.length() != moments.grid.length() || count != moments.grid.n_cells()) {
        throw std::invalid_argument("fields and moments must use the same grid");
    }
    if (!std::isfinite(params.te) || params.te < 0.0 ||
        !std::isfinite(params.eta) || params.eta < 0.0 ||
        !std::isfinite(params.nu) || params.nu < 0.0 ||
        !std::isfinite(params.n_floor) || params.n_floor <= 0.0) {
        throw std::invalid_argument("te, eta, and nu must be finite and nonnegative; "
                                    "n_floor must be finite and positive");
    }

    const double dx = grid.dx();
    const auto j = current(fields);
    std::vector<Vec3> electric_at_nodes(count, Vec3{0.0, 0.0, 0.0});

    for (std::size_t i = 0; i < count; ++i) {
        const double n = moments.n[i];
        if (n < params.n_floor) {
            continue;
        }

        const auto prev = grid.previous_node(i);
        const auto next = grid.next_node(i);
        const Vec3 B = {fields.B[i].x,
                        0.5 * (fields.B[prev].y + fields.B[i].y),
                        0.5 * (fields.B[prev].z + fields.B[i].z)};

        const Vec3 ideal = cross(B, moments.u[i]);
        const Vec3 hall = cross(j[i] / n, B);
        const double dn_dx = (moments.n[next] - moments.n[prev]) / (2.0 * dx);
        const Vec3 pressure = {-params.te * dn_dx / n, 0.0, 0.0};
        const Vec3 resistive = j[i] * params.eta;
        const Vec3 laplacian_j = ((j[prev] - j[i]) + (j[next] - j[i])) / dx / dx;
        const Vec3 hyperdiffusive = laplacian_j * (-params.nu);
        electric_at_nodes[i] = ideal + hall + pressure + resistive + hyperdiffusive;
    }

    YeeFields diagnosed = fields;
    for (std::size_t i = 0; i < count; ++i) {
        const auto next = grid.next_node(i);
        diagnosed.E[i] = electric_at_nodes[i];
        diagnosed.E[i].x = 0.5 * (electric_at_nodes[i].x + electric_at_nodes[next].x);
    }
    return diagnosed;
}

}  // namespace pic1d
