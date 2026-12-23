"""Check a dense shifted-square trajectory with a short, exact integer reference."""

from math import comb
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import mpz

from gfn_aligned_octet_second import AUX, ORACLE
from gfn_discovery_direct_chain import ROOT, kernel, prepare
from gfn_discovery_direct_gain import FIXED, HIGH, LOW, N, R, T, center, shift, value
from gfn_discovery_direct_short import word_limit
from gfn_discovery_shift_checkpoint import generate
from gfn_dither_device import initializer


PERIOD = 256
SEED = 20261221601
MULTIPLIERS = (1, 3, 1)


def digits(number, base):
    assert number >= 0
    result = []
    while number:
        number, digit = divmod(number, base)
        result.append(int(digit))
    return result


def small_controls():
    """Compare the signed difference test with explicit modular arithmetic."""
    rng = Random(SEED)
    n, k = 64, 4
    checks = wrong = 0
    for _ in range(32):
        base = 2*rng.randrange(2**16, 2**18)
        modulus = base**n+1
        block = [rng.randrange(base) for _ in range(k)]
        target = 2*value(block, base)
        actual = value(block*(n//k), base)
        for t, a in enumerate(MULTIPLIERS, 1):
            actual = 512*a*actual**2 % modulus
            target = 512*a*target**2
            degree = 1 << t
            assert (actual*(1-base**k)**degree-target) % modulus == 0
            expected = digits(target, base)
            assert len(expected) < n and actual < modulus-1

            def valid(rows, wrap):
                differences = rows.copy()
                for _ in range(degree):
                    delayed = [wrap*x for x in differences[-k:]]+differences[:-k]
                    differences = [x-y for x, y in zip(differences, delayed, strict=True)]
                for i, x in enumerate(expected):
                    differences[i] -= x
                initial = carry = center(-differences[0], base)
                for delta in differences:
                    carry, rest = divmod(delta+carry, base)
                    if rest:
                        return False
                return carry == -initial

            rows = digits(actual, base)
            rows.extend([0]*(n-len(rows)))
            assert valid(rows, -1) and not valid(rows, 1)
            recode = [rng.randrange(-1, 2) for _ in rows]
            equivalent = [x+base*y-z for x, y, z in zip(rows, recode, shift(recode), strict=True)]
            assert valid(equivalent, -1)
            assert value(equivalent, base) == actual
            for i in (0, k-1, k, n-1):
                damaged = equivalent.copy()
                damaged[i] += 1
                assert not valid(damaged, -1)
                wrong += 1
            checks += 1
    print("Small integer, equivalent carry, wrong wrap, rejected digit faults",
          checks, checks, checks, wrong)


def guard_source():
    """Use the existing independent 64-bit twisted transform only on high parts."""
    assert fmpz(AUX).is_prime() and 2*N*2**36 < AUX < 1 << 62
    root = pow(3, (AUX-1)//(2*N), AUX)
    assert pow(root, N, AUX) == AUX-1
    start = ORACLE.index("// Separate 64-bit Montgomery arithmetic.")
    code = ORACLE[start:ORACLE.index("I ramp(", start)]
    for token, v in (("MONT_ONE", 2**64 % AUX), ("MONT_SQUARE", 2**128 % AUX),
                     ("MONT_ROOT", root*2**64 % AUX), ("LENGTH_INVERSE", pow(N, -1, AUX))):
        assert token in code
        code = code.replace(token, f"{v}ULL")
    return f"constexpr Unsigned prime = {AUX}ULL;\n"+code


def fixture(base, multipliers=MULTIPLIERS):
    assert N % PERIOD == 0 and 8*PERIOD < N
    rng = Random(SEED)
    block = [rng.randrange(-base//2, base//2) for _ in range(PERIOD-1)]
    block.append(rng.randrange(base//3, base//2))
    packet = list(map(str, block))
    # The short reference stays below 2,100 base-B digits after three squares.
    target = 2*mpz(value(block, base))
    for t in range(len(multipliers)+1):
        if t:
            target = 512*multipliers[t-1]*target**2
        row = digits(target, mpz(base))
        assert 0 < len(row) < 2100
        packet.append(str(len(row)))
        packet.extend(map(str, row))
    return "\n".join(packet)+"\n"


def prepare_dense(folder, s):
    plans = prepare(folder, s)
    fields = kernel.CASES[s][0]+FIXED
    plan = plans[0]
    assert plan.scale == plans[1].scale and N == 2**21
    generate(folder, plan, fields)
    (folder/"high_square.hpp").write_text(guard_source())
    coefficients = [[(-1)**j*comb(d, j) for j in range(d+1)] for d in (1, 2, 4, 8)]
    (folder/"dense_constants.hpp").write_text(f"""
constexpr int period = {PERIOD};
constexpr U seed = {SEED % 2**32}u;
const Big base("{plan.radix}");
const Big product("{s*T}");
constexpr I inverse_limit[] = {initializer(map(word_limit, fields))};
constexpr I normalization[] = {initializer((N//8)*pow(R, -1, q) % q for q in fields)};
constexpr int coefficients[4][9] = {initializer(map(initializer, coefficients))};
""")
    return plan


def run_endpoint(folder, s):
    plan = prepare_dense(folder, s)
    binary = folder/"dense"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=45)
    print("Endpoint", s)
    run([binary], input=fixture(plan.radix), text=True, check=True, timeout=180)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    small_controls()
    for endpoint in (LOW, HIGH):
        with TemporaryDirectory() as tmp:
            run_endpoint(Path(tmp), endpoint)
