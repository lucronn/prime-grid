"""Build isolated variants of the same 16M-word signed PRP transform."""
from pathlib import Path
import argparse
import subprocess
import os

here = Path(__file__).resolve().parent
os.chdir(here)
opts = argparse.ArgumentParser()
opts.add_argument("--planar", action="store_true")
opts.add_argument("--phase", action="store_true")
opts.add_argument("--radix16", action="store_true")
opts.add_argument("--middle-test", action="store_true")
opts.add_argument("--capture", action="store_true")
opts.add_argument("--center", action="store_true")
opts.add_argument("--checked-read", action="store_true")
opts.add_argument("--trace", action="store_true")
opts.add_argument("--field", choices=("compare", "wide", "loose"))
opts.add_argument("--limbs", action="store_true")
opts.add_argument("--compact", action="store_true")
opts.add_argument("--pipeline", choices=("reference", "fused"))
args = opts.parse_args()
if args.phase and (args.planar or not args.compact):
    opts.error("--phase requires --compact and uses its own weight layout")
name = ("planar" if args.planar else "original") + ("-limbs" if args.limbs else "")
if args.phase:
    name = name.replace("original", "phase")
if args.compact:
    name += "-compact"
if args.radix16:
    if not args.compact:
        opts.error("--radix16 requires --compact")
    name += "-radix16"
if args.middle_test and (not args.radix16 or args.pipeline):
    opts.error("--middle-test needs --radix16 and selects its own executable")
if args.capture:
    if not (args.phase and args.limbs) or args.radix16 or args.pipeline:
        opts.error("--capture uses --phase --limbs --compact and selects its own executable")
    name += "-capture"
if args.center:
    if name != "planar-limbs-compact" or args.pipeline:
        opts.error("--center is an isolated --planar --limbs --compact comparison")
    name += "-center"
if args.checked_read:
    if name != "planar-limbs-compact" or args.pipeline == "reference":
        opts.error("--checked-read uses the planar compact fused build")
    name += "-checked-read"
if args.trace:
    if name != "planar-limbs-compact-checked-read" or args.pipeline:
        opts.error("--trace requires --planar --limbs --compact --checked-read")
    name += "-trace"
if args.field:
    if name != "planar-limbs-compact-checked-read" or (args.pipeline and args.field == "compare"):
        opts.error("--field uses --planar --limbs --compact --checked-read with a single mode for a pipeline")
    name += "-field-" + args.field
dest = here / name
marin = dest / "marin"
(marin / "ocl").mkdir(parents=True, exist_ok=True)
base = here.parent / "scaled"
host = (base / "marin/engine_gpu.h").read_text()
kernel = (base / "marin/ocl/kernel.h").read_text()
probe = (base / "probe.cpp").read_text()


def change(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"unexpected source near {old}")
    return text.replace(old, new)


if args.limbs:
    start = kernel.index("INLINE uint64 reduce(")
    end = kernel.index("#ifdef MARIN_COMPACT_WEIGHT", start)
    arith = Path("arith.cl").read_text()
    if args.field:
        arith = "#if FIELD_MODE == 0\n" + arith + "\n#else\n" + Path("field.cl").read_text() + "\n#endif\n"
        definition = {"compare": 0, "wide": 1, "loose": 2}[args.field]
        host = change(host, "src << src_ocl_kernel;", f'''src << "#define FIELD_MODE {definition}\\n";
        src << src_ocl_kernel;''')
    kernel = kernel[:start] + arith + "\n" + kernel[end:]
    if args.field:
        begin = kernel.index("// Radix-4\nINLINE void fwd4(")
        stop = kernel.index("// Winograd,", begin)
        kernel = (kernel[:begin] + "#if FIELD_MODE == 2\n" + Path("loose.cl").read_text() +
                  "\n#else\n" + kernel[begin:stop] + "\n#endif\n" + kernel[stop:])
        begin = kernel.index("INLINE void sqr22(")
        stop = kernel.index("INLINE void mul22(", begin)
        kernel = (kernel[:begin] + "#if FIELD_MODE == 2\n#define sqr22 loose_square\n#else\n" +
                  kernel[begin:stop] + "\n#endif\n" + kernel[stop:])

if args.phase:
    (marin / "scaled-weights.h").write_text(Path("phase-weights.h").read_text())
    host = host.replace("2 * n * sizeof(uint64)", "phase_words * sizeof(uint64)")
    host = change(host, "ptr, 2 * _n * sizeof(uint64)", "ptr, phase_words * sizeof(uint64)")
    host = change(host, "_weight.resize(2 * n);", "_weight.resize(phase_words);")
    host = host.replace("const size_t pair = k / 4 + (k % 4) * (n / 4);", "")
    host = change(host, "_weight[2 * pair]", "phase_weight(_weight.data(), k, false)")
    host = change(host, "_weight[2 * pair + 1]", "phase_weight(_weight.data(), k, true)")
    host = change(host, "weight[2 * (k / 4 + (k % 4) * (n / 4)) + 0]",
                  "phase_weight(weight, k, false)")
    marker = "// Add carry and mul"
    kernel = change(kernel, marker, Path("phase.cl").read_text() + "\n" + marker)

if args.planar:
    # The two separate carry kernels use opposite halves of this device table.
    if args.compact:
        # Directly emit the two planes in canonical order for the CPU as well.
        weights = (here.parent / "scaled-weights.h").read_text()
        weights = change(weights, "const size_t slot = (j % 4) * (n / 4) + j / 4;", "")
        weights = change(weights, "weights[2 * slot] = weight;", "weights[n + j] = weight;")
        weights = change(weights, "weights[2 * slot + 1] = inverse;", "weights[j] = inverse;")
        (marin / "scaled-weights.h").write_text(weights)
        host = change(host, "_weight[2 * pair]", "_weight[n + k]")
        host = change(host, "_weight[2 * pair + 1]", "_weight[k]")
        host = host.replace("const size_t pair = k / 4 + (k % 4) * (n / 4);", "")
    else:
        host = change(host, "_gpu->write_weight(_weight.data());", """
        {
            std::vector<uint64> planar(2 * n);
            for (size_t j = 0; j < n; ++j) {
                const size_t pair = (j % 4) * (n / 4) + j / 4;
                planar[j] = _weight[2 * pair + 1];
                planar[j + n] = _weight[2 * pair];
            }
            _gpu->write_weight(planar.data());
        }""")
    marker = "#define LOAD_W2_4(DST, BASE) loadg2(4, (DST), &weight2[(BASE)], N_SZ / 4)"
    kernel = change(kernel, marker, """
    #define SPLIT_PLANAR 1
    INLINE void planar_four(ulong2 *pairs, uint group, __global const ulong *w) {
        const ulong4 f = vload4(group, w + N_SZ), b = vload4(group, w);
        for (uint j = 0; j < 4; ++j) pairs[j] = (ulong2)(f[j], b[j]);
    }
    #define LOAD_W2_4(DST, BASE) planar_four(DST, BASE, weight)
    """)

if args.compact:
    # For this exact 64 x 256 x 1024 decomposition the largest radix-4
    # table index is sj2 = (N/4 - 1) / 2. Only N/4 words per direction
    # are read. The last radix-2 stage still needs both full half tables.
    host = host.replace("const size_t root_bytes = 3 * n * sizeof(uint64);",
                        "const size_t root_bytes = (3 * n / 2) * sizeof(uint64);")
    host = change(host, "std::vector<uint64> root(3 * n);", "std::vector<uint64> root(3 * n / 2);")
    host = change(host, "_write_buffer(_root, ptr, 3 * _n * sizeof(uint64));",
                        "_write_buffer(_root, ptr, (3 * _n / 2) * sizeof(uint64));")
    host = change(host, "_gpu->alloc_memory();", """
        if (n != (1u << 24) || _reg_count != 4 || auxSplitProgram || compactWeightProgram)
            throw std::runtime_error("unexpected table configuration");
        _gpu->alloc_memory();""")
    table = (here.parent / "balanced/include/marin/ibdwt.h").read_text()
    root_start = table.index("static void roots(")
    root_end = table.index("// Init weights", root_start)
    roots = table[root_start:root_end]
    roots = roots.replace("&root[n + n]", "&root[n + n / 4]")
    split = roots.index("uint64 * const r4 =")
    roots = roots[:split] + change(roots[split:], "s <= n / 4", "s <= n / 16")
    table = table[:root_start] + roots + table[root_end:]
    (marin / "ibdwt.h").write_text(table)
    kernel = change(kernel, "&root[N_SZ + N_SZ]", "&root[N_SZ + N_SZ / 4]")

end = ')SCALED";'
if args.checked_read:
    # Only normalized register downloads have the field-word invariant.
    # Keep the stock prefill for all other buffer types in the engine.
    ocl = (here.parent / "balanced/include/marin/ocl.h").read_text()
    tag = "void _read_buffer("
    first = ocl.index(tag)
    last = ocl.index("\n\t}", first) + 3
    routine = ocl[first:last]
    checked = routine.replace("_read_buffer(", "_read_field_buffer(")
    checked = checked[:checked.index("// Fill the buffer")] + (
        "std::memset(ptr, 0xff, size);\n\t\t" + checked[checked.index("_sync();"):])
    (marin / "ocl.h").write_text(change(ocl, routine, routine + "\n\t" + checked))
    marker = "void create_kernels()"
    host = change(host, marker, """void read_field_reg(uint64 *ptr, size_t reg) {
        if (_reg_segmented || reg >= _reg_count) throw std::logic_error("invalid register");
        _read_field_buffer(_reg, ptr, _n * sizeof(uint64), reg * _n * sizeof(uint64));
    }
    """ + marker)
    read = "_gpu->read_field_reg(d, size_t(src));"
    if not args.pipeline and not args.trace and not args.field:
        marker = "\tvoid get(uint64 * const d, const Reg src) const override"
        host = change(host, marker, "\tbool compare_original = false, simulate_short_read = false;\n" + marker)
        read = "if (compare_original) _gpu->read_reg(d, size_t(src));\n        else " + read
        read += "\n        if (simulate_short_read) d[n-1] = UINT64_MAX;"
    host = change(host, "_gpu->read_reg(d, size_t(src));", read)
    marker = "const uint64 field = mod_mul(d[k], _weight[k]);"
    host = change(host, marker, """if (d[k] >= MOD_P) throw std::runtime_error("invalid downloaded field word");
            """ + marker)
if args.center:
    kernel = change(kernel, end, Path("center.cl").read_text() + "\n" + end)
    host = "#define MARIN_CENTER 1\n" + host
if args.radix16:
    # Extend the old table at the end so both kernels can share inputs.
    host = host.replace("(3 * n / 2) * sizeof(uint64)",
                        "(3 * n / 2 + middle_words) * sizeof(uint64)")
    host = change(host, "(3 * _n / 2) * sizeof(uint64)",
                  "(3 * _n / 2 + middle_words) * sizeof(uint64)")
    host = change(host, "std::vector<uint64> root(3 * n / 2);",
                  "std::vector<uint64> root(3 * n / 2 + middle_words);")
    host = change(host, "ibdwt::roots(n, root.data());", """
            ibdwt::roots(n, root.data());
            middle_roots(root.data() + 3 * n / 2);""")
    host = change(host, "class gpu : public ocl::device",
                  '#include "middle.h"\nclass gpu : public ocl::device')
    host = change(host, '#define CREATE_KERNEL_TRANSFORM(name)',
                  '#define MARIN_RADIX16 1\n#define CREATE_KERNEL_TRANSFORM(name)')
    if args.middle_test:
        marker = 'void square_mul(const Reg rsrc, const uint32 a = 1) const override'
        host = change(host, marker, "gpu* raw() { return _gpu; }\n    " + marker)
    kernel = change(kernel, end, Path("radix16.cl").read_text() + "\n" + end)
kernel = change(kernel, end, "\n" + Path("fused.cl").read_text() + "\n" + Path("split.cl").read_text() + "\n" + end)
marker = "void create_kernels()"
host = change(host, marker, '#include "device.h"\n\t' + marker)
if args.field == "compare":
    host = "#define MARIN_FIELD_TRIAL 1\n" + host
    host = change(host, marker, '#include "field-check.h"\n\t' + marker)
    host = change(host, "_gpu->create_kernels();", """_gpu->create_kernels();
        _gpu->load_variants(src.str());""")
    method = 'void square_mul(const Reg rsrc, const uint32 a = 1) const override'
    host = change(host, method, "void field_mode(unsigned m) { _gpu->field_mode(m); }\n    " + method)
    kernel = change(kernel, end, Path("field-check.cl").read_text() + "\n" + end)
if args.trace:
    # Historical positive control. The trace test has its own modulus,
    # table guard and register layout, separate from the PRP executable.
    control = "335079413"
    probe = change(probe, "332268407", control)
    host = change(host, "332268407", control)
    table = marin / "scaled-weights.h"
    table.write_text(change(table.read_text(), "332268407", control))
    if host.count("reg_count != 4") != 2:
        raise ValueError("unexpected trace register guards")
    host = host.replace("reg_count != 4", "reg_count != 8")
    host = change(host, marker, '#include "trace.h"\n\t' + marker)
    method = 'void square_mul(const Reg rsrc, const uint32 a = 1) const override'
    host = change(host, method, "gpu* raw() { return _gpu; }\n    " + method)
    kernel = change(kernel, "Only for the 2^24-word transform of M332268407.",
                    "Isolated 2^24-word transform for M" + control + ".")
    kernel = change(kernel, end, Path("trace.cl").read_text() + "\n" + end)
if args.capture:
    if host.count("reg_count != 4") != 2:
        raise ValueError("unexpected register guards")
    host = host.replace("reg_count != 4", "reg_count != 6")
    host = change(host, marker, '#include "capture.h"\n\t' + marker)
    method = 'void square_mul(const Reg rsrc, const uint32 a = 1) const override'
    host = change(host, method,
                  '''void collect(const std::vector<unsigned>& digits, size_t *regs) {
        _gpu->accumulate_powers(digits, regs);
    }
    ''' + method)
    kernel = change(kernel, end, Path("capture.cl").read_text() + "\n" + end)
marker = 'void square_mul(const Reg rsrc, const uint32 a = 1) const override'
host = change(host, marker, """
    void series(size_t reg, size_t scratch, unsigned count, unsigned variant,
                unsigned scale = 1, bool paced = false) {
        _gpu->series(reg, scratch, count, variant, scale, paced);
    }
    """ + marker)
(marin / "engine_gpu.h").write_text("#include <chrono>\n#include <thread>\n" + host)
(marin / "ocl/kernel.h").write_text(kernel)
inputs = probe[:probe.index("void save(")] + probe[probe.index("// The stock get_mpz"):probe.index("Big near_half_input")]
if args.trace:
    inputs += probe[probe.index("Big near_half_input"):probe.index("unsigned number(")]
if args.pipeline:
    variant = 0
    if args.pipeline == "fused":
        variant = 3 if args.radix16 else 1
    # In checked_segment register 2 is used only to stage the multiply after
    # each run of squares. It can hold the intermediate spectra in between.
    start = probe.index("    while (count > 0)", probe.index("void square_group("))
    end = probe.index("\n}", start)
    probe = probe[:start] + f"""
    if (count) gpu.series(reg, 2, count, {variant}, final_scale, throttle);""" + probe[end:]
    source = dest / (args.pipeline + ".cpp")
    source.write_text(probe)
    binary = dest / args.pipeline
else:
    (dest / "inputs.h").write_text(inputs)
    source, binary = "measure.cpp", dest / "measure"
    if args.middle_test:
        source, binary = "middle-test.cpp", dest / "middle-test"
    if args.capture:
        source, binary = "capture.cpp", dest / "capture"
    if args.checked_read and not args.field:
        source, binary = "read-test.cpp", dest / "read-test"
    if args.trace:
        source, binary = "trace.cpp", dest / "trace"
subprocess.run(["/usr/bin/clang++", "-std=c++20", "-O3", "-DGPU", "-DCL_SILENCE_DEPRECATION",
                "-I.", "-I..", "-I", name, "-I../balanced/include", "-I../balanced/include/marin",
                "-isystem", "/opt/homebrew/opt/gmp/include", source, "-L/opt/homebrew/opt/gmp/lib",
                "-lgmpxx", "-lgmp", "-framework", "OpenCL", "-o", binary], check=True)
print(binary)
