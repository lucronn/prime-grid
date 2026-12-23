#pragma once

#include "gfn_progression.cuh"

namespace progression {
// Canonical Montgomery input in [1,q). Only the low 32 bits enter.
inline U signed_tag(Digits z, U q) {
    const U low = z.a | (z.b << 29);
    return (low * (q-low)) >> 1;
}
} // namespace progression
