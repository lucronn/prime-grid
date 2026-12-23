// Keep the reference arithmetic and checkpoint constants in their own CUDA module.
#define COLUMN_KERNELS
#include "gfn_family_column_link.cuh"
#include "gfn_skipped_dispatch.cuh"

namespace column_entry {
// Global constant pointers also emit dispatch entries in device constant memory.
Kernel k1() { return folded_ring::pipeline<1>; }
Kernel k3() { return folded_ring::pipeline<3>; }
Kernel s1() { return resident::pipeline<1>; }
Kernel s3() { return resident::pipeline<3>; }
}
