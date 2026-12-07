#pragma once

#include "moments.h"

#include <vector>

namespace pic1d {

struct YeeFields {
    Grid1D grid;
    std::vector<Vec3> E;  // Ex at cell centers, Ey and Ez at nodes
    std::vector<Vec3> B;  // Bx at nodes, By and Bz at cell centers

    YeeFields(const Grid1D& grid, std::vector<Vec3> E, std::vector<Vec3> B);
};

struct OhmParams {
    double te{0.0};
    double eta{0.0};
    double nu{0.0};
    double n_floor{1e-10};
};

YeeFields faraday(const YeeFields& fields, double dt);
std::vector<Vec3> current(const YeeFields& fields);
YeeFields ohms_law(const YeeFields& fields, const Moments& moments, const OhmParams& params);
Fields gather_fields(const YeeFields& fields, double x);

}  // namespace pic1d
