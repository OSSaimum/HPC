#include "moments.h"

namespace pic1d {

Moments deposit_moments(const Population& population, const Grid1D& grid) {
    Moments moments{grid, {}, {}};
    moments.n.resize(grid.n_cells(), 0.0);
    moments.u.resize(grid.n_cells(), Vec3{0.0, 0.0, 0.0});

    // First accumulate particle weight and weighted velocity at each node.
    for (const auto& ion : population.particles) {
        if (ion.weight == 0.0) {
            continue;
        }
        const auto stencil = grid.cic_stencil(ion.particle.x);
        const double left_weight = ion.weight * (1.0 - stencil.right_fraction);
        const double right_weight = ion.weight * stencil.right_fraction;

        moments.n[stencil.left] += left_weight;
        moments.n[stencil.right] += right_weight;
        moments.u[stencil.left] = moments.u[stencil.left] + ion.particle.v * left_weight;
        moments.u[stencil.right] = moments.u[stencil.right] + ion.particle.v * right_weight;
    }

    // Convert to density and bulk velocity. Empty nodes keep zero velocity.
    for (std::size_t node = 0; node < grid.n_cells(); ++node) {
        const double weight = moments.n[node];
        moments.n[node] = weight / grid.dx();
        if (weight > 0.0) {
            moments.u[node] = moments.u[node] / weight;
        }
    }
    return moments;
}

}  // namespace pic1d
