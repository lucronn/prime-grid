"""Compare direct and paired carry products on the fourth-power prime grid."""

from hashlib import sha256
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_rotated_recover as reference
from gfn_discovery_direct_kernel import CARRY, PLAN
from gfn_discovery_dot import source
from gfn_discovery_even_one import bounds as carry_bounds
from gfn_discovery_parity_check import center, value
from gfn_five_sources import _replace
from gfn_fourth_link import linked, panels


MODES = ("recovery", "linear", "projection")
PAIRED = "e2fff1b9b9a44a476fab8647a10f864bc90c0b2a4259cad53d6d5a97d3493296"


def variant(files, mode):
    """Change the first matrix, both projections, or all paired dots."""
    if mode not in MODES:
        raise ValueError(f"unsupported fourth-power carry mode {mode}")
    return selective(files, {"recovery": (5,), "linear": (2, 5, 6, 8),
                             "projection": (5, 6)}[mode])


def selective(files, lengths):
    """Use direct products only at the specified dot lengths."""
    def condition(values):
        return " || ".join(f"Count=={n}" for n in values)

    all_lengths = (2, 5, 6, 8)
    assert lengths and set(lengths) <= set(all_lengths)
    header = files[CARRY]
    if sha256(header.encode()).hexdigest() != PAIRED:
        raise ValueError("expected the linked fourth-power paired carry")
    original = source(header, "linear")
    return files | {CARRY: _replace(original, condition(all_lengths), condition(lengths))}


def check_operands(plans):
    """No signed pair input may wrap before the cross terms cancel modulo 2^64."""
    limits = carry_bounds(15)
    raw = max(limits[q] for q in reference.VARIABLE)
    projected = max(v for _, _, v in reference.signed_limits())
    centered = max(reference.FIXED)//2
    residual = max(abs(w) for p in plans for a in (1, 3) for w in p.projection(a)[2])
    # The residual uses the only weights outside the centered field rows.
    # The output h and previous h are both bounded by the 15-bit lift proof.
    peaks = raw+centered, projected+residual, max(projected, 10_801_059)+centered
    assert max(peaks) < 1 << 31
    print("Absolute paired operand bounds, first / projection / output", *peaks)


def compile_driver(binary, plans):
    """Use the linked carry and plan verbatim inside separate host namespaces."""
    units = ["#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>",
             f"constexpr int n = {reference.LENGTH};",
             'int read_word() { int x; if (scanf("%d",&x)!=1) exit(2); return x; }']
    cases = []
    driver = _replace(reference.DRIVER, "namespace short_carry", "namespace direct")
    for index, plan in enumerate(plans):
        original = linked(plan.radix, False)
        params = "".join(reference.parameters(plan, a) for a in (1, 3))
        assert original[PLAN] == params
        for arm, mode in enumerate(("paired", *MODES)):
            files = original if mode == "paired" else variant(original, mode)
            header = files[CARRY].removeprefix("#pragma once\n")
            body = _replace(header, f"#include <{PLAN}>", files[PLAN])
            name = f"{mode}_{index}"
            units.extend([f"namespace {name} {{", body, driver, "}"])
            for a in (1, 3):
                selector = 4*(index+len(plans)*arm)+a
                cases.append(f"case {selector}: {name}::step<{a}>(); break;")
    units.extend(["int main() { switch (read_word()) {", *cases, "default: return 1; } }"])
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-Wall", "-Wextra", "-Werror", "-x", "c++", "-", "-o", binary],
        input="\n".join(units), text=True, check=True, timeout=30)


def replay(binary, plans):
    """Compare all 33 returned integers per position, then check the signed ring."""
    rng = Random(20261223091)
    n = reference.LENGTH
    bounds = reference.signed_limits()
    steps = faults = 0
    for index, plan in enumerate(plans):
        radix = plan.radix
        modulus = radix**n+1
        decode = radix*pow(plan.s, -1, modulus) % modulus
        digits = [rng.randrange(-radix//2, radix//2) for _ in range(n)]
        bits = [x & 1 for x in digits]
        image = [[center(x*s, q) for x in digits] for q, _, _, s in plan.fields]
        expected = decode*value(digits, radix) % modulus
        for a in (1, 3, 3, 1):
            raw = reference.inverse_planes(plan, image)
            draws = [8*rng.randrange(8192)+4 for _ in range(n)]
            selector = 4*index+a
            rows = reference.generated(binary, selector, raw, bits, draws)
            next_digits = reference.verify(plan, a, digits, raw, draws, rows, bounds)
            expected = a*expected**2 % modulus
            assert decode*value(next_digits, radix) % modulus == expected
            damaged = bits.copy()
            damaged[n//2] ^= 1
            for arm, mode in enumerate(MODES, 1):
                trial = selector+4*len(plans)*arm
                assert reference.generated(binary, trial, raw, bits, draws) == rows, mode
                parity = reference.generated(binary, trial, raw, damaged, draws)
                wrap = reference.generated(binary, trial, raw, bits, draws, wrong_wrap=True)
                assert parity[1].bit != rows[1].bit and wrap[0].v != rows[0].v
                for bad in (parity, wrap):
                    try:
                        reference.verify(plan, a, digits, raw, draws, bad, bounds)
                    except AssertionError:
                        faults += 1
                    else:
                        raise AssertionError(f"{mode} accepted a corrupted carry")
            steps += 1
            digits = next_digits
            bits = [r.bit for r in rows]
            image = list(zip(*(r.words for r in rows)))
    comparisons = steps*n*len(MODES)
    print("Steps, paired row comparisons, matching integers, matching outputs, rejected faults",
          steps, comparisons, comparisons*33, comparisons*11, faults)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    endpoints = panels()
    radices = (endpoints["low"], endpoints["high"], 4*596_303_557_241**4)
    plans = [reference.plan(radix) for radix in radices]
    check_operands(plans)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"compare"
        compile_driver(binary, plans)
        replay(binary, plans)
