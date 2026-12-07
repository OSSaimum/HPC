#pragma once

#include "grid.h"
#include "population.h"

#include <vector>

namespace pic1d {

struct Moments {
    Grid1D grid;
    std::vector<double> n;  // Number density per unit length at each node
    std::vector<Vec3> u;    // Ion bulk velocity at each node
};

Moments deposit_moments(const Population& population, const Grid1D& grid);

}  // namespace pic1d
