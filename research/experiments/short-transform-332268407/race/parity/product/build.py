"""Rebuild the guarded Metal worker and an isolated fault-injection variant."""
import os
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
os.chdir(here)
src = Path("../../checked-prpll/src")
cl = src/"cl"
if (src.parent/"revision").read_text() != "1f58cbc624bc8659f01ee556398bf164f32a500d":
    raise ValueError("unexpected source revision")
if sys.argv[1:] not in ([], ["--wrap"]):
    raise SystemExit("expected no arguments or --wrap")
fault = bool(sys.argv[1:])
build = Path("wrap" if fault else "normal")
build.mkdir(exist_ok=True)


def change(code, old, new):
    if code.count(old) != 1:
        raise ValueError((old, code.count(old)))
    return code.replace(old, new)


def shader(name, edits):
    marker = "#elif FFT_TYPE == FFT3161\n"
    parts = (Path("..")/name).read_text().split(marker)
    if len(parts) != len(edits) + 1:
        raise ValueError(name)
    for i, replacements in enumerate(edits, 1):
        region, sep, tail = parts[i].partition("#elif FFT_TYPE == FFT323161")
        for old, new in replacements:
            region = change(region, old, new)
        if i == 1 and name != "carry.cl":
            region = helpers + region
        parts[i] = region + sep + tail
    (build/name).write_text(marker.join(parts))


helpers = "\n#ifndef PRODUCT_FIELD\n#define PRODUCT_FIELD\n"
helpers += Path("checksum.cl").read_text() + "\n#endif\n"
store = """  u32 reduced = checkSubgroup(subtotal);
  if ((me & 31u) == 0) partial[get_global_id(0) >> 5] = reduced;
"""
shader("fftp.cl", [[
    ("P(u32) savedBits) {", "P(u32) savedBits, CP(uint2) checkWeights, P(u32) partial) {"),
    ("  u32 packedBits = 0;", "  u64 subtotal = 0;\n  u32 packedBits = 0;"),
    ("    packedBits |= ((u32)in[p].x", """    subtotal += checkPair(checkDigit(in[p].x), checkDigit(in[p].y), checkWeights[g*WIDTH+p]);
    packedBits |= ((u32)in[p].x"""),
    ("  savedBits[g*G_W+me]", store + "  savedBits[g*G_W+me]"),
]])

# The test binary adds one entire CRT modulus to coefficient zero,
# after the near-limit check and before any carry or field reduction.
inject = """
  if ((parity & 2u) && weights.x == 1u) {
    tmp1 = add(tmp1, make_i96((i64)0x0fffffffdffffffful, (u32)0x80000001u));
  }
""" if fault else ""
_, _, rest = (Path("../carryinc.cl").read_text()
              .partition("Word2 OVERLOAD weightAndCarryPair(GF31 u31, GF61 u61,"))
first = rest.split("  iCARRY midCarry;")[0]
if not first.endswith("P(u32) counters) {\n"):
    raise ValueError("carry signature")
signature = "Word2 OVERLOAD weightAndCarryPair(GF31 u31, GF61 u61," + first
shader("carryinc.cl", [[], [
    (signature, signature.replace("counters) {", "counters, uint2 weights, u64* checkSum) {")),
    ("  Word a = carryStep(tmp1, &midCarry, b1);", inject + "  Word a = carryStep(tmp1, &midCarry, b1);"),
    ("  Word b = carryStep(tmp2, outCarry, b2);", """  i96 raw1 = hasInCarry ? sub(tmp1, inCarry) : tmp1;
  i96 raw2 = sub(tmp2, midCarry);
  *checkSum += checkPair(checkCoefficient(raw1), checkCoefficient(raw2), weights);
  Word b = carryStep(tmp2, outCarry, b2);"""),
]])
shader("carry.cl", [[
    ("P(u32) counters) {", """P(u32) counters, CP(uint2) checkWeights, P(u32) partial) {
#if CARRY_LEN != 8 || G_W != 64 || WIDTH != 512 || BIG_HEIGHT != 8192
#error Unsupported checksum layout
#endif
  u64 subtotal = 0;"""),
    ("line+i),counters);", "line+i),counters,checkWeights[p],&subtotal);"),
    ("  carryOut[G_W * g + me] = carry;", store + "  carryOut[G_W * g + me] = carry;"),
]])
worker = Path("../worker.cpp").read_text()
worker = change(worker, "struct CheckedBlock {", '#include "field.h"\n\nstruct CheckedBlock {')
worker = change(worker, "    fs::path file(", "    " + Path("product.inc").read_text() + "\n    fs::path file(")
worker = change(worker, "        gpu.kfftP.setFixedArgs(3,a);", "        initProducts();")
worker = change(worker, """            if (k == end) gpu.bufStage << gpu.bufCheck;
            gpu.kCarryA.setFixedArgs(5,off,stats);
            gpu.modMul(gpu.bufCheck, gpu.bufData);""", "            checkedMultiply(k);")
worker = change(worker, "(limit - start) % interval)", "((limit - start) % interval && !(control && limit == origin + block)))")
worker = change(worker, "stream ? k + interval : end", "stream ? std::min(k + interval, end) : end")
worker = change(worker, "if (!stream || k + interval == end)", "if (!stream || k + interval >= end)")
(build/"worker.cpp").write_text(worker)

files = sorted((src/"cuda").glob("*.cuh")) + sorted(cl.glob("*.cl"))
overrides = {name: build/name for name in ("fftp.cl", "carry.cl", "carryinc.cl")}
overrides["carryfused.cl"] = Path("../carryfused.cl")
files = [overrides.get(f.name, f) for f in files]
with (build/"bundle.cpp").open("wb") as dest:
    subprocess.run(["bash",src.parent/"genbundle.sh",*files,"--",*sorted((cl/"gcd").glob("*.cl"))],
                   check=True, stdout=dest)
objects = [p for p in sorted((src.parent/"build-metal").glob("*.o")) if p.name not in ("bundle.o","main.o")]
flags = ["clang++","-std=c++20","-O3","-DNDEBUG","-flto","-DMETAL_BACKEND","-I.",
         "-I"+str(src),"-I"+str(src/"metal"),"-isystem","/opt/homebrew/include"]
if fault:
    flags.append("-DTEST_WRAP")
subprocess.run([*flags,"-c",build/"bundle.cpp","-o",build/"bundle.o"],check=True)
subprocess.run([*flags,"-L/opt/homebrew/lib",build/"worker.cpp",build/"bundle.o",*objects,
                "-lgmpxx","-lgmp","-framework","Metal","-framework","Foundation","-o",build/"checked-8m"],check=True)
