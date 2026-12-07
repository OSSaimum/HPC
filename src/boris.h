#pragma once

#include "vec3.h"

namespace pic1d {

struct Particle {
    double x;
    Vec3 v;
};

struct Fields {
    Vec3 E;
    Vec3 B;
};

struct Step {
    double dt;
    double q_over_m;
};

Particle boris_push(const Particle& particle, const Fields& fields, const Step& step);

}  // namespace pic1d
