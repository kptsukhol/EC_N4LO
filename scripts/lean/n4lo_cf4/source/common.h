#pragma once
#include <array>
#include <cstdint>
#include <vector>

// P(d)-scaled projected integrands, one common denominator per block.
using Poly = std::array<int64_t,10>;
using Forms = std::array<std::array<int,21>,121>;
struct Product {
    std::array<uint8_t,10> dots{};
    Poly poly{};
};
