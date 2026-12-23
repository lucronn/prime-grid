"""Retain the same 40-block placement while recomputing column addresses in the loop."""

import gfn_skip_scale_packed as packed
from gfn_five_sources import _replace


PORTS = """struct Ports {
    U* dst;
    const U* src;
    int field;
    bool inverse;
    bool held;
};

__device__ __forceinline__ Ports ports(U* work, U* scratch, int id, bool narrow, int epoch) {
    const bool invert = id < column_blocks;
    if ((invert && epoch >= tiles-1) || (!invert && epoch == 1)) return {};
    const bool held = !invert && epoch == 0;
    const int tile = invert ? epoch : (held ? tiles-1 : epoch-2);
    const int piece = invert ? id : (id < carry_blocks ? id-10 : id-carry_blocks);
    const int field = narrow ? 4+(id-carry_blocks)/4 : piece/2;
    const int offset = narrow ? 8*(id&3) : 16*(piece&1);
    U* wide = work+field*length+tile*width+offset;
    U* ring_slot = scratch+((tile%slots)*fields+field)*plane+offset;
    if (held) return {wide,wide,field,true,true};
    if (invert) return {ring_slot,wide,field,true,false};
    return {wide,ring_slot,field,false,false};
}

"""

# The grid shape is 40 by 1024, so both register minima always select the input.
# Making the limit epoch-dependent discourages hoisting fixed addresses into
# the preheader, where the earlier compiler spilled them to local memory.
REMATERIALIZE = """            const int limit = epoch+block_threads;
            int column_id, column_thread;
            asm volatile("min.u32 %0, %1, %2;" : "=r"(column_id) : "r"(id), "r"(limit));
            asm volatile("min.u32 %0, %1, %2;" : "=r"(column_thread) : "r"(physical), "r"(limit));
"""

DISPATCH = """            const auto task = ports(work,scratch,column_id,upper,epoch);
            if (task.src) {
                const int lane = virtual_lane(column_thread%threads,upper);
                const Bank* bank = roots+task.field;
                S* tile = storage[upper].column;
                using pair_transform::detail::ring_columns;
                if (!task.inverse) ring_columns<false,false>(task.dst,task.src,bank,tile,lane,upper);
                else if (task.held) ring_columns<true,true>(task.dst,task.src,bank,tile,lane,upper);
                else ring_columns<true,false>(task.dst,task.src,bank,tile,lane,upper);
            }
"""


def sources(point, *, scaled=True, rematerialize=True):
    data = packed.sources(point, scaled=scaled)
    key = packed.native.ring.HEADER
    source = data[key]
    marker = "template<int A>\n__global__ void __launch_bounds__(block_threads,1)"
    source = _replace(source, marker, PORTS+marker)
    source = _replace(source, "    const int lane = virtual_lane(physical%threads,upper);\n", "")
    start = source.index("            // Lower blocks")
    end = source.index("        }\n    }\n}\n} // namespace ring", start)
    ids = REMATERIALIZE if rematerialize else "            const int column_id = id, column_thread = physical;\n"
    data[key] = source[:start]+ids+DISPATCH+source[end:]
    return data
