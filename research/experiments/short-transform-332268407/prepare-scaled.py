"""Build a separate signed-digit benchmark with the inverse length in its weights."""
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parent
source = root / "balanced"
out = root / "scaled"
marin = out / "marin"
(marin / "ocl").mkdir(parents=True, exist_ok=True)

def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"unexpected input for {old}")
    return text.replace(old, new)

host = (source / "include/marin/engine_gpu.h").read_text()
host = replace_once(host, '#include "ibdwt.h"', '#include "ibdwt.h"\n#include "scaled-weights.h"')
host = replace_once(host, "ibdwt::weights_widths(n, q,", "scaled_weights(n, q,")
host = replace_once(host, "_gpu->set_weight_compact(compactWeightProgram);",
                    'if (compactWeightProgram) throw std::runtime_error("scaled probe needs full weights");\n'
                    '\t\t_gpu->set_weight_compact(false);')
(marin / "engine_gpu.h").write_text(host)

# The signed probe uses carry_weight_mul_p1 for both square_mul and mul.
kernel = (source / "marin.cl").read_text()
kernel = replace_once(kernel, "lift_four(mod_mul4(mod_mul4(x[gid], INV_N_2), wi))",
                      "lift_four(mod_mul4(x[gid], wi))")
(marin / "ocl/kernel.h").write_text('#pragma once\nstatic constexpr char src_ocl_kernel[] = R"SCALED('
                                     + kernel + ')SCALED";\n')
probe = (root / "probe.cpp").read_text()
probe = replace_once(probe, 'if (id != "stock" && id != "balanced")', 'if (id != "scaled")')
probe = replace_once(probe, 'save(work / (id + "-4279.bin"), read_reg(gpu, 0));',
                     'expect(gpu, 0, read_value(work / "prp-verified-4279.bin"), "released step 4279");')
probe = replace_once(probe, "PASS saved step 4279", "PASS scaled step 4279")
(out / "probe.cpp").write_text(probe)
subprocess.run(["/usr/bin/clang++", "-std=c++20", "-O3", "-DGPU", "-DCL_SILENCE_DEPRECATION",
                "-I.", "-Iscaled", "-Ibalanced/include", "-Ibalanced/include/marin",
                "-I/opt/homebrew/opt/gmp/include", "scaled/probe.cpp", "-L/opt/homebrew/opt/gmp/lib",
                "-lgmpxx", "-lgmp", "-framework", "OpenCL", "-o", "scaled/probe"],
               cwd=root, check=True)
