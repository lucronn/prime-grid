"""Generate and check the compact-to-ordinary link for the four-span verifier."""

from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_family_shared_backend as backend
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_discovery_shift_launch import CLANG, RUNTIME, HOST, EXTRA


TABLE = "gfn_family_link_tables.h"
HEADER = "gfn_family_link.cuh"
# Local commitment to the nine staged files, including the generated tables.
MANIFEST = "298db23370c8d67270a189aac6f064b9669628b5fce929e8acdf6950c0055a3c"
LIMB = 1 << 30
UNIT = 1 << 40


def limbs(value):
    assert 0 <= value < 1 << 182
    return initializer([value >> (30*j) & (LIMB-1) for j in range(5)] + [value >> 150])


def centered(x, q):
    return (x+q//2) % q - q//2


def basis(name, moduli, scales, bound):
    # One signed 30-bit limb per column except for the unsigned top of Q.
    primes = moduli[:6]
    q = prod(primes)
    weights = [q//p for p in primes]+[q]
    mass = sum(p//2 for p in primes)
    assert q > 10000*bound and mass*200 < UNIT
    assert q < 1 << 182 and all(w < 1 << 152 for w in weights[:-1])
    assert all(0 < p < 1 << 31 for p in moduli)
    assert (mass+4)*LIMB + 4*(1 << 32) < 1 << 63
    assert 3*UNIT + mass < 1 << 63
    inv = [pow(w*scales[j], -1, p) for j, (p, w) in enumerate(zip(primes, weights[:6], strict=True))]
    reciprocals = [(UNIT+p//2)//p for p in primes]
    rows = [initializer(centered(w*scales[j], p) for w in weights)
            for j, p in enumerate(moduli) if j >= 6]
    data = [initializer(inv), initializer(reciprocals), initializer(map(limbs, weights)),
            initializer(rows), limbs(bound)]
    return f"LINK_TABLE Basis {name} = {initializer(data)};\n", weights


def tables(plan):
    c = plan.radix
    assert backend.LOW <= c <= backend.HIGH and 458 <= plan.d <= 638
    assert c % 2 == 0 and c == plan.d*plan.s
    high = c >> 138
    assert high > 1_300_000 and (high+2)*640 < 1 << 31
    assert (2*plan.d+1)*1024 < high
    fields = [f[0] for f in plan.fields]
    compact, weights = basis("small", fields, [f[-1] for f in plan.fields], c)
    wide, _ = basis("wide", backend.FIELDS, [1]*12, 3*c//2)
    exports = []
    for p in backend.FIELDS:
        row = [centered(w*plan.d, p) for w in weights]+[centered(-c, p)]
        assert sum(abs(x)*(q//2) for x, q in zip(row[:6], fields[:6], strict=True)) + 644*p < 1 << 63
        exports.append(initializer(row))
    return (compact+wide+f"LINK_TABLE int exports[12][8] = {initializer(exports)};\n"
            f"constexpr int radix_head = {high};\n")


def stage(folder, p):
    (folder/backend.CONSTANTS).write_text(backend.ordinary.constants(p=p))
    (folder/TABLE).write_text(tables(p))
    (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+EXTRA)


def cuda(folder):
    unit = f"#include <{HEADER}>\n"
    run([CLANG, "-std=c++17", "-I", folder, "-I", backend.ROOT, "-x", "cuda",
         "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-fsyntax-only", "-"],
        text=True, input=unit, check=True, timeout=30)
    kernels = list(kernel_bodies(folder, unit))
    assert len(kernels) == 2
    for name, _, ops in kernels:
        print(name, "PTX instructions", sum(ops.values()), "barriers", ops["bar.sync"])
        assert ops["bar.sync"] == 1
        assert not any(op.startswith(("div.", "rem.")) for op in ops), ops


def main():
    from gfn_family_shared_replay import plans
    for i, p in enumerate(plans()):
        print("Plan", p.d, p.radix)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            stage(folder, p)
            if i < 2:
                cuda(folder)
            binary = backend.compile_cpp(folder, "gfn_family_link_host")
            run([binary], check=True, timeout=20)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
