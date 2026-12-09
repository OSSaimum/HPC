#pragma once

#include "fields.h"

namespace pic1d {

struct StepParams {
    Step ion_step;
    OhmParams ohm;
};

struct HybridState {
    Population ions;
    YeeFields fields;
    Moments moments;
};

struct Prediction {
    Population ions;
    YeeFields fields;
    Moments moments;
};

HybridState init_state(const Population& ions, const YeeFields& fields, const StepParams& params);
Prediction predictor1(const HybridState& state, const StepParams& params);
Prediction predictor2(const HybridState& state, const Prediction& first, const StepParams& params);
HybridState corrector(const HybridState& state, const Prediction& second, const StepParams& params);
HybridState advance(const HybridState& state, const StepParams& params);

}  // namespace pic1d
