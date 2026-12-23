"""Test signed high-word fusion on the original K and single-dot carries."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
import re

import gfn_discovery_even_native as parent
import gfn_discovery_pivot_native as pivot
from gfn_five_sources import _replace


FAMILIES = ("K", "short")
METHODS = ("base", "move", "wide")
PINS = {
    "484_K_move": "0a1e793e292eadb20d4c259a8adebd9e41a30a1d13064f26f9e4baca71b59846",
    "484_K_wide": "cd796ac637106368d3a0066f7ee981e1bae7fd41cdfe08ea97486a26815e7a0b",
    "484_short_move": "8b3a9513fba8416bb1bb25471088c33eb7efec3eb1626ae296c2998aa4e180e7",
    "484_short_wide": "23ab68b5a4461631015ba185e573e81ea2f148b0ec3a6533a74776b0fbf0b08e",
}

ORIGINAL = """    const S low = S(U(x)*(2u-U(q)));
    return S(U(x>>32)-U(high(low,q)));"""
PRODUCT = """    S low = S(U(x)*(2u-U(q)));"""
HIGH = """    return S((x+W(I(low)*(-q)))>>32);"""
MOVE = PRODUCT+"""
#if defined(__CUDA_ARCH__)
    asm("mov.b32 %0, %1;" : "=r"(low) : "r"(low));
#endif
"""+HIGH
WIDE = """#if defined(__CUDA_ARCH__)
    S word;
    asm("{ .reg .b32 xlo, xhi, low, unused; .reg .b64 total; "
        "mov.b64 {xlo,xhi}, %1; mul.lo.u32 low, xlo, %2; "
        "mad.wide.s32 total, low, %3, %1; mov.b64 {unused,%0}, total; }"
        : "=r"(word) : "l"(x), "r"(2u-U(q)), "r"(-q));
    return word;
#else
"""+PRODUCT+"\n"+HIGH+"\n#endif"
BODIES = {"base": ORIGINAL, "move": MOVE, "wide": WIDE}


def check_words():
    """Compare compiled host expressions to an exact signed quotient and break a wrong sign."""
    from gfn_discovery_parity_grid import PRIMES

    radix = 1 << 32
    half = radix//2
    edges = (-half, -half+1, -1, 0, 1, half-2, half-1)
    rng = Random(20261222)
    cases = []
    counterexamples = 0
    for q in PRIMES:
        assert 0 < q < half and q % (1 << 19) == 1 and q*(2-q) % radix == 1
        samples = [(h, low) for h in edges for low in edges]
        samples.extend((rng.randrange(-half, half), rng.randrange(-half, half))
                       for _ in range(512))
        for h, low in samples:
            x = h*radix + low*q % radix
            quotient, remainder = divmod(x-low*q, radix)
            assert remainder == 0
            wrong = (-low+half) % radix-half
            mismatch = ((x+wrong*q)//radix-quotient) % radix != 0
            assert mismatch == (low == -half)
            counterexamples += mismatch
            cases.append(f"{x % (radix**2)} {q} {quotient % radix}\n")
    assert (len(PRIMES), len(cases), counterexamples) == (64, 35904, 448)
    driver = """#include <cstdint>
#include <cstdio>
using U = uint32_t;
using S = int32_t;
using W = unsigned long long;
using I = int64_t;
S high(S x, S y) { return S((I(x)*y)>>32); }
"""
    for name, body in BODIES.items():
        driver += f"S {name}(W x, S q) {{\n{body}\n}}\n"
    driver += """
int main() {
    W x;
    S q;
    U expected;
    while (scanf("%llu %d %u", &x, &q, &expected) == 3) {
        if (U(base(x,q)) != expected || U(move(x,q)) != expected ||
            U(wide(x,q)) != expected) return 1;
    }
    return feof(stdin) ? 0 : 2;
}
"""
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"check"
        run(["c++", "-std=c++17", "-O2", "-x", "c++", "-", "-o", binary],
            input=driver, text=True, check=True)
        run([binary], input="".join(cases), text=True, check=True)
    print("Fields, host vectors, sign counterexamples", len(PRIMES), len(cases), counterexamples)


def stage(root, case, families, write):
    import gfn_discovery_parity_kernel as parity
    from gfn_discovery_match_t4 import manifest

    with TemporaryDirectory() as tmp, redirect_stdout(None):
        parent.stage(Path(tmp), families, True)
        inputs = {}
        for family in families:
            basis = Path(tmp)/f"{case}_{family}"/"parity"
            inputs[family] = {f.name: f.read_text() for f in basis.iterdir()}
    for family, source in inputs.items():
        for method, body in BODIES.items():
            arm = f"{case}_{family}_{method}"
            folder = root/arm/"parity"
            if write:
                folder.mkdir(parents=True)
            data = source.copy()
            header = parity.kernel.CARRY
            data[header] = _replace(source[header], ORIGINAL, body)
            for name, text in data.items():
                if write:
                    (folder/name).write_text(text)
                assert (folder/name).read_bytes() == text.encode()
            print(arm, "source", manifest(data))


def audit(root, case, families):
    from gfn_discovery import MIXED, PLAIN
    from gfn_discovery_carry_pivot import first
    from gfn_discovery_centered_native import BINARIES
    from gfn_discovery_continuous_t4 import exponent as second_bits
    from gfn_discovery_joint_reference import exponent as first_bits
    from gfn_discovery_parity_work import percent

    prefix = first_bits(first()) if case == "484" else second_bits()
    for family in families:
        profiles = {}
        for method in METHODS:
            arm = f"{case}_{family}_{method}"
            folder = root/arm/"parity"
            digest = pivot.canonical(folder/"square.cubin")
            print(arm, "normalized", digest)
            if method == "base":
                pin = BINARIES[case, "skipped"] if family == "K" else parent.IMAGES[case, family]
            else:
                pin = PINS[arm]
            assert pin == digest
            profiles[method] = pivot.inspect(folder, pin)
            regs = sorted(map(int, re.findall(r"\bREG:(\d+)", (folder/"resource.txt").read_text())))
            assert len(regs) == 8
            print(arm, "registers", regs)
        for method in METHODS[1:]:
            passed = True
            for bits in ("0"*PLAIN, prefix[29:29+MIXED]):
                for mode in ("sum", "peak"):
                    base = pivot.interval(profiles["base"], bits, mode)
                    trial = pivot.interval(profiles[method], bits, mode)
                    delta = tuple(y-x for x, y in zip(base, trial, strict=True))
                    passed &= delta[0] < 0 and delta[1] < 0 and delta[2] <= 0
                    print(case, family, method, len(bits), bits.count("1"), mode,
                          "delta", delta, "% saved", percent(base, trial))
            print(case, family, method, "static gate", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("case", choices=parent.CASES)
    parser.add_argument("--families", choices=FAMILIES, nargs="+", default=FAMILIES)
    args = parser.parse_args()
    check_words()
    stage(args.root, args.case, args.families, args.action == "stage")
    if args.action == "audit":
        audit(args.root, args.case, args.families)
