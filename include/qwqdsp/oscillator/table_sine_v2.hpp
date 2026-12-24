#pragma once
#include "table_sine.hpp"

namespace qwqdsp_oscillator {

template<class T, std::size_t kTableBits = 12>
using TableSineV2 = TableSine<T, kTableBits, LinearInterpolation>;

} // namespace qwqdsp_oscillator
