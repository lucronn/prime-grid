"""Stage the four-span wide backend, check its bounds, CUDA and full-plane arithmetic."""

from collections import Counter
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_discovery_ordinary as ordinary
from gfn_discovery_ordinary_t4 import CONSTANTS, WEIGHTS
from gfn_discovery_parity_kernel import plan
from gfn_discovery_parity_grid import HIGH, LOW, N
from gfn_discovery_shift_launch import CLANG, HOST, RUNTIME
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_five_sources import _replace

ROOT = Path(__file__).resolve().parent
FIELDS = ordinary.REPLAY
BACKEND = "gfn_family_shared_backend.cuh"
WORK = "gfn_family_wide_transform.cuh"
WORD = 1 << 32


def bounds():
    q = prod(FIELDS)
    mass = 6+sum(r//2 for r in FIELDS)
    high = sum((r//2)*(q//r//LOW**2) for r in FIELDS)+6*(q//LOW**2)+mass+1
    assert high < 1 << 42
    assert 10000*3*N*(3*HIGH//2)**2 < q
    assert 5*mass*(1 << 27)+(1 << 42) < 1 << 63
    assert 2*HIGH < 1 << 161
    for r in FIELDS:
        assert r < (1 << 30) and (r-1) % (2*N) == 0
        assert 8*r*r < 2*r*WORD < 1 << 63
        assert (6*(1 << 27)+(1 << 30))*r < r*WORD
    for base in (LOW, HIGH):
        ordinary.carry_table(base, from_witness=True)
    # The tighter bound must preserve every byte of both archived payloads.
    hashes = ("f05d945554a19f06cf05a01da0d7e0310c4b018cbb0e8a974f946b8a1deec58b",
              "18e4e0689a10e4b521e3bfb9d6ccb8fb2e66c25cfeed561eb2280e4e61fe4b23")
    for base, digest in zip((ordinary.BASE, plan().radix), hashes, strict=True):
        assert sha256(ordinary.carry_table(base).encode()).hexdigest() == digest
    print("Full strip high bound, CRT ratio at upper edge", high, q/(3*N*(3*HIGH//2)**2))


def transform():
    source = (ROOT/"gfn_dither_transform.cuh").read_text()
    source = _replace(source, "constexpr int fields = 11;", "constexpr int fields = 12;")
    begin = source.index("{", source.index("constexpr U primes[fields]"))
    end = source.index("};", begin)+1
    source = source[:begin]+initializer(FIELDS)+source[end:]
    # Omit the historical two-wide and nine-narrow launch wrapper. Retain
    # the 1+4+4 outer kernel and the square's three middle subtrees.
    source = source[:source.index("#if", source.rindex("} // namespace detail"))]
    assert source.count("blockIdx.y+(Wide ? 0 : 2)") == 2
    source = source.replace("blockIdx.y+(Wide ? 0 : 2)", "blockIdx.y")
    return source + "} // namespace dither_transform\n#undef DITHER_INLINE\n"


def factors():
    q = prod(FIELDS)
    scale = WORD // (N//2)
    assert scale == 4096
    rows = []
    for r in FIELDS:
        inverse = scale * pow(q//r, -1, r) % r
        shoup = initializer((inverse, f"{WORD*inverse//r}u"))
        powers = initializer(pow(2, 27*i+32, r) for i in range(6))
        rows.append(initializer((shoup, powers)))
    return f"WIDE_TABLE FastField fast[12] = {initializer(rows)};\n"


def stage(folder, p):
    (folder/CONSTANTS).write_text(ordinary.constants(p=p))
    (folder/WEIGHTS).write_text(ordinary.carry_table(p.radix, from_witness=True))
    (folder/"gfn_family_wide_fields.h").write_text(factors())
    (folder/WORK).write_text(transform())
    (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+"\n#define __constant__ __attribute__((constant))\n")
    emulator = (ROOT/"gfn_dither_transform_test.cpp").read_text()
    emulator = emulator[:emulator.index("template<bool Wide>\nvoid replay")]
    (folder/"wide_columns.h").write_text(
        _replace(emulator, "gfn_dither_transform.cuh", WORK)+"} // namespace\n")


def cuda(folder):
    unit = f"""
#include "{BACKEND}"
void test(unsigned* out, unsigned* x, unsigned* y, unsigned* a, unsigned* b, const uint2* table) {{
    shared_wide::calculate(out,x,x,3,a,b,table);
    shared_wide::calculate(x,x,y,1,a,b,table);
}}
"""
    run([CLANG, "-std=c++17", "-I", folder, "-I", ROOT, "-x", "cuda",
         "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-fsyntax-only", "-"],
        input=unit, text=True, check=True, timeout=30)
    names = []
    for name, _, ops in kernel_bodies(folder, unit):
        if "ordinary_carry" in name:
            continue
        names.append(name)
        divisions = {k: v for k, v in ops.items() if k.startswith(("div.", "rem."))}
        assert not divisions, divisions
        print("Kernel, virtual instructions, barriers", name, sum(ops.values()), ops["bar.sync"])
    assert len(names) == 5
    assert sum("columns" in name for name in names) == 2
    assert sum("middle" in name for name in names) == 2
    assert sum("carry" in name for name in names) == 1


def compile_cpp(folder, name, *extra):
    binary = folder/name
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         ROOT/(name+".cpp"), "-lgmpxx", "-lgmp", *extra, "-o", binary], check=True, timeout=30)
    return binary


def physical(folder):
    binary = compile_cpp(folder, "gfn_family_shared_physical")
    output = run([binary], check=True, stdout=PIPE, text=True, timeout=100).stdout
    totals = Counter()
    seen = set()
    for line in output.splitlines():
        a, b, s, t = line.split()
        field, product = int(a), int(b)
        assert (field, product) not in seen
        seen.add((field, product))
        first = (field+product)%2
        totals[product, first, 0] += float(s)
        totals[product, first, 1] += float(t)
        totals[product, first, 2] += int(float(s) > float(t))
    assert seen == {(j, k) for j in range(12) for k in range(2)}
    for k in range(2):
        for order in range(2):
            old, new, wins = (totals[k, order, j] for j in range(3))
            print("Product, packed first, slow CPU, packed CPU, wins", k, order,
                  round(old, 6), round(new, 6), wins)
    print("Exact physical output words", len(seen)*N)
    run([binary, "--connected"], check=True, timeout=100)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    bounds()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder, plan())
        cuda(folder)
        physical(folder)
