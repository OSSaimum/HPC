#include "population.h"

namespace pic1d {

Population push_population(const Population& population, const Fields& fields, const Step& step) {
    Population advanced = population;
    for (auto& ion : advanced.particles) {
        ion.particle = boris_push(ion.particle, fields, step);
    }
    return advanced;
}

}  // namespace pic1d
