#include "fields.h"

namespace pic1d {
namespace {

Vec3 interpolate(const std::vector<Vec3>& values, const CicStencil& stencil) {
    const auto& left = values[stencil.left];
    const auto& right = values[stencil.right];
    return left * (1.0 - stencil.right_fraction) + right * stencil.right_fraction;
}

}  // namespace

Fields gather_fields(const YeeFields& fields, double x) {
    const auto& grid = fields.grid;
    const double wrapped = grid.wrap_position(x);
    const auto nodes = grid.cic_stencil(wrapped);
    const auto centers = grid.cic_stencil(wrapped - 0.5 * grid.dx());

    const Vec3 E_nodes = interpolate(fields.E, nodes);
    const Vec3 E_centers = interpolate(fields.E, centers);
    const Vec3 B_nodes = interpolate(fields.B, nodes);
    const Vec3 B_centers = interpolate(fields.B, centers);

    return {{E_centers.x, E_nodes.y, E_nodes.z},
            {B_nodes.x, B_centers.y, B_centers.z}};
}

}  // namespace pic1d
