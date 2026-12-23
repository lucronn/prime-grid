"""Test variable-radix Phi10 squares against the saved transform and exact host arithmetic."""

from array import array
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from random import Random
from struct import pack
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from flint import ctx, fmpz

from grid_phi10_supply import HERE, MASK, PHI, SIZE, M, axes, candidate, odd, packed
from grid_phi10_shift import LO, HI, SHIFT

sys.path.insert(0, str(PHI/"cuda"))
from assemble import checked
from uniform import full_order, verify_tenth


def words(n):
    limbs = [(n >> shift) % (1 << 64) for shift in (0, 64, 128)]
    return "{" + ", ".join(f"{v}ull" for v in limbs) + "}"


def build(directory):
    # Use the checked transform and its host emulation of CUDA lane permutations.
    (directory/"arithmetic.cuh").write_text(checked()["arithmetic.cuh"])
    host = (PHI/"cuda"/"check.cpp").read_text()
    preamble, marker, _ = host.partition("// C_k = sum")
    assert marker
    (directory/"transform.inc").write_text(preamble+"}\n")
    cofactors, weights = [], []
    for q, _, _ in packed.FIELDS:
        part = packed.Q//q
        cofactors.append(words(part))
        weights.append(str(128*pow(5*part, -1, q) % q))
    (directory/"weights.inc").write_text(
        "constexpr grid_phi10_carry::Wide modulus = " + words(packed.Q) + ";\n"
        "constexpr grid_phi10_carry::Wide cofactors[] = {" + ",\n".join(cofactors) + "};\n"
        "constexpr uint32_t weights[] = {" + ", ".join(weights) + "};\n")
    exe = directory/"control"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-Wno-pass-failed", "-I", directory, "-isystem", "/opt/homebrew/include",
         HERE/"grid_phi10_step.cpp", "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp", "-o", exe],
        check=True)
    return exe


def compare(exe, bases):
    rng = Random(16991)
    raw, expected = bytearray(), array("I")
    assert expected.itemsize == 4 and sys.byteorder == "little"
    cases = 0
    for b in bases:
        bound = packed.bound(b, M)
        for n in (4, 32, 256):
            edges = (0, b//2, b*b//2, b*b//2+b//2, bound-1)
            for multiplier in (1, 11):
                for parity in (0, 1):
                    y = []
                    for i in range(4*n):
                        if (i+parity) % 2:
                            value = rng.randrange(-bound, bound+1)
                        else:
                            value = rng.choice(edges) + rng.randrange(-1, 2)
                            value *= rng.choice((-1, 1))
                        y.append(value)
                    raw.extend(pack("<4Q", b % 2**64, b >> 64, n, multiplier))
                    out = packed.carry(y, b, multiplier)
                    for q, _, _ in packed.FIELDS:
                        scale = 5*pow(128, -1, q) % q
                        raw.extend(array("I", (v*scale % q for v in y)).tobytes())
                        expected.extend(v % q for v in out)
                    cases += 1
    result = run(["rtk", "proxy", exe], input=raw, capture_output=True, check=True)
    assert result.stdout == expected.tobytes()
    print("Carry cases and compared output words", cases, len(expected))


def check_witness(a, b, n, x, support):
    # A Jacobi -1 base must have Euler sign -1 when n is prime.
    assert a.jacobi(n) == -1
    d = prod(support)
    h = pow(a, (n-1)//(2*d), n)
    sign = pow(h, d, n) == n-1
    missing = [p for p in support if gcd(n, pow(h, d//p, n)+1) != 1] if sign else []
    accepted = sign and not missing
    w = pow(a, (n-1)//x, n)
    assert accepted == full_order(w, n, x, [2, *support])
    assert accepted == verify_tenth(b, w, power=16)
    return sign, missing


def proof_examples():
    # These inputs are in the reduced descent range. FLINT checks the
    # resulting certificates independently of the order calculation.
    inputs = [a for a in range(6, 330, 2)
              if a % 11 in (3, 8) and odd(a) > 3 and fmpz(odd(a)).is_prime()]
    primes = full = early = tests = 0
    retries = []
    seen = set()
    for row in combinations(inputs, 4):
        support = sorted(set(map(odd, row)))
        if len(support) < 4:
            continue
        b = prod(row)
        if b in seen:
            continue
        seen.add(b)
        x = fmpz(b)**16
        n = 1+x*(x-1)*(x*x+1)
        assert n % 11 == 7
        sign, missing = check_witness(fmpz(11), b, n, x, support)
        accepted = sign and not missing
        full += accepted
        if sign and missing:
            for a in range(2, 65):
                if a == 11 or fmpz(a).jacobi(n) != -1:
                    continue
                retry_sign, retry_missing = check_witness(fmpz(a), b, n, x, support)
                if not retry_sign:
                    break
                if not retry_missing:
                    retries.append((b, missing, a))
                    accepted = True
                    break
        prime = bool(n.is_prime())
        assert not prime or sign
        assert accepted == prime, (b, sign, missing)
        primes += prime
        early += not sign
        tests += 1
        if tests == 640:
            break
    assert (tests, primes, full, early, len(retries)) == (640, 7, 3, 633, 4)
    print("Reduced cases, FLINT primes, first passes, Euler failures", tests, primes, full, early)
    print("B, missing components, successful alternate", retries)
    print("Total order passes after retries", full+len(retries))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    values = axes()
    mask = MASK.read_bytes()
    ranks = [0, SIZE-7]
    rng = Random(782)
    while len(ranks) < 30:
        rank = rng.randrange(SIZE)
        if mask[rank//8] & (1 << (rank % 8)):
            ranks.append(rank)
    assert all(mask[r//8] & (1 << (r % 8)) for r in ranks)
    bases = [candidate(values, r)["B"] for r in ranks]
    with TemporaryDirectory() as folder:
        executable = build(Path(folder))
        compare(executable, bases)
        run(["rtk", "proxy", executable, str(bases[1])], check=True)
        shifted = [d << SHIFT for d in (LO, LO+1, HI-1, HI)]
        compare(executable, shifted)
        run(["rtk", "proxy", executable, str(shifted[0])], check=True)
    proof_examples()
