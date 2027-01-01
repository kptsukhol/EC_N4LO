#pragma once
#include <array>
#include <cstdint>
#include <vector>

namespace cf4 {
// n is the integer part of each exponent. The basis carries the shifts in epsilon.
// Pad unused coordinates with zeros. c is a canonical residue in [0,p).
using Index=std::array<int8_t,20>;
struct Weight { Index n; int c; };
static_assert(sizeof(Weight)==24);
}
