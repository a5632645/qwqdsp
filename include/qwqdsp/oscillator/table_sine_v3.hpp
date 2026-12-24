#pragma once
#include "table_sine.hpp"

namespace qwqdsp_oscillator {

template<class T, std::size_t kTableBits = 12>
using TableSineV3 = TableSine<T, kTableBits, QuadraticInterpolation>;

} // namespace qwqdsp_oscillator
