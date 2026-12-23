"""Compare row-local and original cooperative signed squares on a free T4."""

from pathlib import Path
import sys

import gfn_ring_chain_t4 as chain
import gfn_t4


ROWS = "gfn_ring_row_kernel.cuh"
ROUNDS = 16
WARMUP = 10


def probe_source(source):
    from gfn_five_sources import _replace

    source = _replace(source, '#include "gfn_ring_kernel.cuh"', f"""#include "gfn_ring_kernel.cuh"
#include "{ROWS}"
static_assert(ring::threads == row::threads && ring::blocks == row::blocks &&
              ring::scratch_words == row::scratch_words);""")
    source = _replace(source, """bool resource() {
    const auto kernel = reinterpret_cast<const void*>(ring::pipeline<A>);""",
                      "void resource(const void* kernel) {")
    source = _replace(source, "    return fits;", """    require(fits && active==2 && attr.maxThreadsPerBlock==512 &&
            attr.sharedSizeBytes==32768 && attr.localSizeBytes==0 && attr.numRegs<=64,
            "cooperative resource gate");""")
    source = _replace(source, "void boundary(U* trial,",
                      "void boundary(const void* kernel, int poison, U* trial,")
    source = _replace(source, "cudaMemset(scratch,0xa5,", "cudaMemset(scratch,poison,")
    source = _replace(source, "reinterpret_cast<const void*>(ring::pipeline<A>),", "kernel,")
    source = _replace(source, "void run(bool one, bool three)", "void run()")
    start = source.index("    if (one) boundary")
    end = source.index("    check(cudaFree(scratch))", start)
    checks = []
    resources = []
    for namespace, poison in (("ring", "0xa5"), ("row", "0x5a")):
        for mult in (1, 3):
            kernel = f"reinterpret_cast<const void*>({namespace}::pipeline<{mult}>)"
            resources.append(f"    resource<{mult}>({kernel});")
            checks.append(f"    boundary<{mult}>({kernel},{poison},trial,scratch,roots,draws,"
                          "middle,input,inverse,coefficients,random);")
    source = source[:start]+"\n".join(checks)+"\n"+source[end:]
    start = source.index("    const bool one = resource")
    end = source.index("    chain();", start)
    return source[:start]+"\n".join(resources)+"\n    measure_sync();\n    run();\n"+source[end:]


def chain_source(source):
    from gfn_five_sources import _replace

    source = source[source.index("__global__ void compare_chain"):]
    source = _replace(source, "    const auto advance = [&](int arm,", """    struct Dispatch {
        const void* one;
        const void* three;
    };
    const Dispatch original{reinterpret_cast<const void*>(ring::pipeline<1>),
                            reinterpret_cast<const void*>(ring::pipeline<3>)};
    const Dispatch revised{reinterpret_cast<const void*>(row::pipeline<1>),
                           reinterpret_cast<const void*>(row::pipeline<3>)};
    const Dispatch arms[] = {original,revised,original};
    const Dispatch ordinary{nullptr,nullptr};
    const auto advance = [&](const Dispatch& selected, int arm,""")
    start = source.index("            if (arm==1 && !last)")
    end = source.index("                check(cudaLaunchCooperativeKernel", start)
    source = source[:start]+"""            if (selected.one && !last) {
                const void* kernel = a==3 ? selected.three : selected.one;
"""+source[end:]
    source = _replace(source, "        advance(arm,draws[0]", "        advance(arms[arm],arm,draws[0]")
    source = _replace(source, "    const auto damage =", """    check(cudaMemcpy(image[2],start[0],bytes,cudaMemcpyDeviceToDevice));
    advance(ordinary,2,draws[0],multipliers,28);
    compare(0);
    const auto damage =""")
    source = _replace(source, "round<6; ++round) {", f"""round<{ROUNDS}; ++round) {{
        if (round==8) {{
            for (int phase=0; phase<2; ++phase) {{
                check(cudaMemcpy(image[0],start[phase],bytes,cudaMemcpyDeviceToDevice));
                prepare(phase);
            }}
        }}""")
    source = _replace(source, "                    check(cudaEventRecord(begin));",
                      """                    const auto& selected = arms[arm];
                    check(cudaEventRecord(begin));""")
    source = _replace(source, "advance(arm,draws[phase]", "advance(selected,arm,draws[phase]")
    source = _replace(source, "                // Commit the control endpoint once, after both comparisons.",
                      """                if (slice==5) {
                    check(cudaMemcpy(image[2],start[phase],bytes,cudaMemcpyDeviceToDevice));
                    advance(ordinary,2,draws[phase],multipliers,count);
                    compare(0);
                }""")
    return _replace(source, "matched==72 && cursor[0]==1188 && cursor[1]==1152",
                    "matched==192 && cursor[0]==3168 && cursor[1]==3072")


class Trial(chain.Trial):
    name = "gfn-ring-rows-four"
    driver = Path(__file__).name
    files = (*chain.Trial.files, driver, ROWS)
    identity = {"calibration": name}
    window = 270
    success = "PASS RING ROWS"

    @classmethod
    def payload(cls):
        from gfn_five_sources import _replace
        from gfn_ring_banks import revised

        data = chain.Trial.payload()
        data[cls.driver] = (gfn_t4.DIR/cls.driver).read_text()
        data[ROWS] = revised(data["gfn_ring_kernel.cuh"]).replace("namespace ring", "namespace row")
        data["gfn_ring_chain.cuh"] = chain_source(data["gfn_ring_chain.cuh"])
        unit = "gfn_ring_probe.cu"
        data[unit] = _replace(probe_source(data[unit]), chain.Trial.success, cls.success)
        return data


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a supervised free trial")
        gfn_t4.main(Trial, __doc__)
