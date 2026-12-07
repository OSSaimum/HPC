#include "grid.h"

#include <cmath>
#include <stdexcept>

namespace pic1d {

Grid1D::Grid1D(double length, std::size_t n_cells)
    : length_(length), n_cells_(n_cells), dx_(0.0) {
    if (!std::isfinite(length) || length <= 0.0 || n_cells == 0) {
        throw std::invalid_argument("the grid needs a finite positive length and at least one cell");
    }
    dx_ = length / n_cells;
    if (dx_ == 0.0) {
        throw std::invalid_argument("grid spacing is too small to represent");
    }
}

double Grid1D::wrap_position(double x) const {
    if (x >= 0.0 && x < length_) {
        return x;
    }
    if (!std::isfinite(x)) {
        throw std::invalid_argument("particle position must be finite");
    }

    double wrapped = std::fmod(x, length_);
    if (wrapped < 0.0) {
        wrapped += length_;
    }
    // Adding the period to a small negative remainder can round up to length.
    return wrapped < length_ ? wrapped : 0.0;
}

CicStencil Grid1D::cic_stencil(double x) const {
    const double node = wrap_position(x) / dx_;
    // Rounding can put a wrapped position on the upper endpoint.
    if (node >= n_cells_) {
        return {0, next_node(0), 0.0};
    }

    const auto left = static_cast<std::size_t>(node);
    return {left, next_node(left), node - left};
}

}  // namespace pic1d
