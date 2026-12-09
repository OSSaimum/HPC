#include "hybrid.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pic1d {
namespace {

YeeFields average_electric_field(const YeeFields& start, const YeeFields& end) {
    if (start.grid.length() != end.grid.length() || start.grid.n_cells() != end.grid.n_cells()) {
        throw std::invalid_argument("fields must use the same grid");
    }

    YeeFields midpoint = start;
    for (std::size_t i = 0; i < start.grid.n_cells(); ++i) {
        midpoint.E[i] = (start.E[i] + end.E[i]) * 0.5;
    }
    return midpoint;
}

Prediction predict_ions(const HybridState& state, YeeFields fields, const Step& step) {
    auto midpoint = average_electric_field(state.fields, fields);
    for (std::size_t i = 0; i < fields.grid.n_cells(); ++i) {
        midpoint.B[i] = (state.fields.B[i] + fields.B[i]) * 0.5;
    }
    auto ions = push_population(state.ions, midpoint, step);
    auto moments = deposit_moments(ions, fields.grid);
    return {std::move(ions), std::move(fields), std::move(moments)};
}

}  // namespace

HybridState init_state(const Population& ions, const YeeFields& fields, const StepParams& params) {
    const double bx = fields.B.front().x;
    if (!std::isfinite(bx) ||
        std::any_of(fields.B.begin(), fields.B.end(), [bx](const Vec3& b) { return b.x != bx; })) {
        throw std::invalid_argument("initial Bx must be finite and constant on the periodic 1D grid");
    }

    auto moments = deposit_moments(ions, fields.grid);
    auto initial_fields = ohms_law(fields, moments, params.ohm);
    return {ions, std::move(initial_fields), std::move(moments)};
}

Prediction predictor1(const HybridState& state, const StepParams& params) {
    auto fields = faraday(state.fields, params.ion_step.dt);
    fields = ohms_law(fields, state.moments, params.ohm);
    return predict_ions(state, std::move(fields), params.ion_step);
}

Prediction predictor2(const HybridState& state, const Prediction& first, const StepParams& params) {
    auto fields = faraday(average_electric_field(state.fields, first.fields), params.ion_step.dt);
    fields = ohms_law(fields, first.moments, params.ohm);
    return predict_ions(state, std::move(fields), params.ion_step);
}

HybridState corrector(const HybridState& state, const Prediction& second, const StepParams& params) {
    auto fields = faraday(average_electric_field(state.fields, second.fields), params.ion_step.dt);
    fields = ohms_law(fields, second.moments, params.ohm);
    return {second.ions, std::move(fields), second.moments};
}

HybridState advance(const HybridState& state, const StepParams& params) {
    const auto first = predictor1(state, params);
    const auto second = predictor2(state, first, params);
    return corrector(state, second, params);
}

}  // namespace pic1d
