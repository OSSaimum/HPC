#include "boris.h"

namespace pic1d {

Particle boris_push(const Particle& particle, const Fields& fields, const Step& step) {
    const double half_qdt_over_m = 0.5 * step.dt * step.q_over_m;
    const Vec3 half_kick = fields.E * half_qdt_over_m;

    const Vec3 v_minus = particle.v + half_kick;

    const Vec3 t = fields.B * half_qdt_over_m;
    const Vec3 s = t * (2.0 / (1.0 + t.norm2()));
    const Vec3 v_prime = v_minus + cross(v_minus, t);
    const Vec3 v_plus = v_minus + cross(v_prime, s);

    const Vec3 v_new = v_plus + half_kick;
    const double x_new = particle.x + 0.5 * step.dt * (particle.v.x + v_new.x);
    return {x_new, v_new};
}

}  // namespace pic1d
