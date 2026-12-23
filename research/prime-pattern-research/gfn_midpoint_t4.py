"""Measure midpoint seed decoding and 32-bit carry on a supervised free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as prior
import gfn_t4


DRIVER = Path(__file__).name
ROUNDS = prior.ROUNDS
WARMUP = prior.WARMUP
SHORT = ("gfn_short_ring_segment.cuh", "gfn_short_ring_kernel.cuh",
         "gfn_short_carry.cuh", "gfn_short_plan.h")

LOOKUP = """
DITHER_STEP uint16_t midpoint(const uint16_t* seeds, U i) {
    const U x = seeds[i & (size/2-1)];
    const U word = i < size/2 ? x : (x>>8) | (x<<8);
    return uint16_t((word & 0xfff8u) | 4u);
}
"""

VALIDATE = """
__global__ void compare_draws(const uint16_t* seeds, const uint16_t* expanded, U* alarm) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    if (short_carry::midpoint(seeds,i) != expanded[i]) atomicOr(alarm,1u);
}

void check_draws(const uint16_t* seeds, const uint16_t* expanded, U* alarm) {
    static_assert(size==short_carry::size && size%256==0);
    check(cudaMemset(alarm,0,sizeof(U)));
    compare_draws<<<size/256,256>>>(seeds,expanded,alarm);
    check(cudaGetLastError());
    U mismatch = 0;
    check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
    require(mismatch==0,"packed draw mismatch");
}
"""

EXPAND = """            check(cudaMemcpy(seeds,buffer,table_bytes/2,cudaMemcpyHostToDevice));
            check(cudaDeviceSynchronize());
            for (U i=0; i<size/2; ++i) {
                const uint16_t x = tables.host[i];
                const uint16_t swapped = uint16_t((x%256u)*256u+x/256u);
                tables.host[i] = uint16_t(8u*(x/8u)+4u);
                tables.host[i+size/2] = uint16_t(8u*(swapped/8u)+4u);
            }
"""


def draw_table(source):
    """Charge one fresh half-table, CPU expansion and both uploads to all arms."""
    from gfn_five_sources import _replace

    source = _replace(source, "double draw_table(Tables& tables) {",
                      VALIDATE+"\ndouble draw_table(Tables& tables, uint16_t* seeds) {")
    source = _replace(source, "done < table_bytes)", "done < table_bytes/2)")
    source = _replace(source, "buffer+done,table_bytes-done", "buffer+done,table_bytes/2-done")
    upload = "            check(cudaMemcpy(tables.draws,buffer,table_bytes,cudaMemcpyHostToDevice));"
    return _replace(source, upload, EXPAND+upload)


def phase(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    Vector vector;", """    Vector vector;
    uint16_t* seeds = allocate<uint16_t>(size/2);""")
    # The seed and step-28 prefix run the original octet carry. After
    # forking, only the short ring consumes vector.draws. Both refreshes
    # and all three other arms always read the full reference thresholds.
    source = _replace(source, "const double draw = draw_table(tables);", """const double draw = draw_table(tables,seeds);
        check_draws(seeds,tables.draws,b.alarm);
        if (interval>=0) vector.draws = seeds;""")
    source = _replace(source, "    short_ring_resources();", """    short_ring_resources();
    resource(14,short_carry::carry<true,1>,256);
    resource(15,short_carry::carry<true,3>,256);""")
    return _replace(source, "    check(cudaFree(plain.scratch));", """    check(cudaFree(plain.seeds));
    check(cudaFree(mixed.seeds));
    check(cudaFree(plain.scratch));""")


def configuration(point):
    original = prior.configuration(point)

    class Trial(original):
        name = "gfn-midpoint-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, *SHORT)
        identity = dict(original.identity, calibration=name)
        success = "PASS MIDPOINT"
        window = 720

        @staticmethod
        def payload():
            import gfn_projection_slices as slices
            import gfn_ring_arithmetic as arithmetic
            from gfn_five_sources import _replace
            from gfn_grid_t4 import CASES

            data = slices.payload(point)
            base = original.payload()
            shift, odd, _ = CASES[point]
            arithmetic.stage(base, odd, shift)
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[arithmetic.PLAN] = base[arithmetic.PLAN]
            carry = _replace(base[arithmetic.CARRY], "struct Row {", LOOKUP+"\nstruct Row {")
            data[arithmetic.CARRY] = _replace(carry, "draws[i]", "midpoint(draws,i)")
            kernel = base[prior.KERNEL].replace("namespace ring", "namespace short_ring")
            gfn_t4.require(kernel.count("draws[index]") == 2, "unexpected cooperative draw sites")
            data[slices.SHORT_KERNEL] = kernel.replace("draws[index]", "short_carry::midpoint(draws,index)")
            data[slices.SHORT_SEGMENT] = _replace(
                data[slices.SHORT_SEGMENT], "oct_carry::launch<true>", "short_carry::launch<true>")
            common = "gfn_pair_common.cuh"
            data[common] = draw_table(data[common])
            data[slices.VARIANTS] = phase(data[slices.VARIANTS])
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], "PASS PROJECTION SLICES", Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=("four", "one"), required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="one supervised free trial")
        mode.add_argument("--status", action="store_true", help="read the usage meter")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            if args.verify is not None:
                sys.argv[1:] = ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
