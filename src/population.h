#pragma once

#include "boris.h"

#include <vector>

namespace pic1d {

struct WeightedParticle {
    Particle particle;
    double weight;
};

struct Population {
    std::vector<WeightedParticle> particles;
};

struct YeeFields;

Population push_population(const Population& population, const Fields& fields, const Step& step);
Population push_population(const Population& population, const YeeFields& fields, const Step& step);

}  // namespace pic1d
