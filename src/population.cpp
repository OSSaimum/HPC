#include "population.h"

#include "fields.h"

namespace pic1d {

Population push_population(const Population& population, const Fields& fields, const Step& step) {
    Population advanced = population;
    for (auto& ion : advanced.particles) {
        ion.particle = boris_push(ion.particle, fields, step);
    }
    return advanced;
}

Population push_population(const Population& population, const YeeFields& fields, const Step& step) {
    Population advanced = population;
    const auto& grid = fields.grid;
    for (auto& ion : advanced.particles) {
        Particle initial = ion.particle;
        initial.x = grid.wrap_position(initial.x);
        const double x_mid = initial.x + 0.5 * step.dt * initial.v.x;
        const Fields local_fields = gather_fields(fields, x_mid);
        ion.particle = boris_push(initial, local_fields, step);
        ion.particle.x = grid.wrap_position(ion.particle.x);
    }
    return advanced;
}

}  // namespace pic1d
