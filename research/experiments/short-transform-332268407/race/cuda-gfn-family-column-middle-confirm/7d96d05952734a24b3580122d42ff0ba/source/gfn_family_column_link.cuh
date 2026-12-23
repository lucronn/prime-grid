// Host launch handles for the module containing just the two dispatch tables.
#pragma once
#include "gfn_skipped_direct_ring.cuh"

namespace column_entry {
using Kernel = void (*)(unsigned*, const folded_transform::Bank*, const uint16_t*,
                        const uint8_t*, uint8_t*);
Kernel k1();
Kernel k3();
Kernel s1();
Kernel s3();
}
