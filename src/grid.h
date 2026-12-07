#pragma once

#include <cstddef>

namespace pic1d {

struct CicStencil {
    std::size_t left;
    std::size_t right;
    double right_fraction;
};

// Uniform periodic nodes at x = i * dx on [0, length).
class Grid1D {
public:
    Grid1D(double length, std::size_t n_cells);

    double length() const { return length_; }
    std::size_t n_cells() const { return n_cells_; }
    double dx() const { return dx_; }
    std::size_t next_node(std::size_t i) const { return (i + 1) % n_cells_; }
    std::size_t previous_node(std::size_t i) const { return i == 0 ? n_cells_ - 1 : i - 1; }
    double wrap_position(double x) const;
    CicStencil cic_stencil(double x) const;

private:
    double length_;
    std::size_t n_cells_;
    double dx_;
};

}  // namespace pic1d
