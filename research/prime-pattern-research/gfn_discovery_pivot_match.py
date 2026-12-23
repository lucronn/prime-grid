"""Check the 15-bit grouped and predecessor carry variants against ordinary powers."""

from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_even_match as match
import gfn_discovery_even_one as one
from gfn_discovery_carry_pivot import first, second, search
from gfn_discovery_parity_check import LIMIT, R, center, mont
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_pivot_native import constants_check, implementation
from gfn_dither_device import initializer
from gfn_five_sources import _replace


def reductions(p):
    rng = Random(20261222107)
    cases = lost_bias = ties = 0
    for q in p.fixed:
        c = center(p.radix, q)
        inverse = 2-q
        assert q*inverse % R == 1
        # Include both signs of the production bound and the entire signed
        # range for P. The non-wrapping proof only needs -L < f < L.
        for x in [-LIMIT, -1_068_651_907, -1, 0, 1, 1_068_651_907, LIMIT-1]:
            pc = x*c
            f_values = [1-LIMIT, -1_895_594_284, -1, 0, 1, 1_895_594_284, LIMIT-1]
            f_values.extend(rng.randrange(1-LIMIT, LIMIT) for _ in range(256))
            f_values.extend((q*low-pc+LIMIT) % R-LIMIT for low in (-LIMIT, 1-LIMIT, LIMIT-1))
            for f in f_values:
                if f == -LIMIT:
                    continue
                expected = mont(pc+f, q)
                biased = pc+LIMIT
                pre = (x*((c*inverse) % R)+f*inverse+LIMIT) % R-LIMIT
                low = (((biased % R)+f-LIMIT)*inverse+LIMIT) % R-LIMIT
                assert pre == low
                quotient, remainder = divmod(biased-pre*q, R)
                assert quotient == expected and remainder == LIMIT-f
                lost_bias += (pc-pre*q)//R != expected
                ties += pre == -LIMIT
                cases += 1
    assert lost_bias and ties and tuple(p.fixed) == PRIMES[:6]
    print(p.d, "scalar reductions, negative ties, missing bias fails", cases, ties, lost_bias)


def ratios(base, trial):
    forward, backward = [], []
    for (q, *_, src), (r, *_, dst) in zip(base.fields, trial.fields, strict=True):
        assert q == r
        forward.append(dst*pow(src, -1, q) % q)
        backward.append(src*pow(dst, -1, q) % q)
        assert forward[-1]*backward[-1] % q == 1
    return forward, backward


def check(folder, original, k):
    """Use the same convolved data to check both delayed reductions on every step."""
    trial, header, params = implementation(original, k, "short_pairs")
    match.stage(folder, original)
    old = ratios(original, one.one_plan(original, 15))
    new = ratios(original, trial)
    ratios_file = folder/"match.hpp"
    text = ratios_file.read_text()
    for src, dst in zip(old, new, strict=True):
        text = _replace(text, initializer(src), initializer(dst))
    ratios_file.write_text(text)

    # Cross-check the exact project body, including z's signed tie, on
    # every actual input to the new paired carry, before using its result.
    anchor = "        if (plan.correct[j]) {"
    for arm in ("short_pre", "short_low"):
        _, alternate, other = implementation(original, k, arm)
        assert other == params
        start = alternate.index("        const S q = plan.q[5+j];")
        end = alternate.index(anchor, start)
        block = alternate[start:end].replace("S word =", "S candidate =")
        header = _replace(header, anchor, "        {\n"+block+
                          "        assert(candidate == word);\n        }\n"+anchor)

    header = _replace(header, "(1u<<20)", str(match.LENGTH//2))
    header = _replace(header, "namespace direct {", "namespace trial {")
    header = _replace(header, "#include <gfn_discovery_direct_plan.h>", params)
    (folder/"trial.hpp").write_text("#include <cassert>\n"+header)
    binary = folder/"matched"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(match.__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=45)
    run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable carry and trajectory checks")
    for base in (first(), second()):
        _, factors, _, _ = search(base)
        constants_check(base, factors)
        reductions(base)
        with TemporaryDirectory() as tmp:
            check(Path(tmp), base, factors)
