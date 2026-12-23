"""Check shifted stage-one powers modulo the 31 recorded Mersenne factors."""
import hashlib
import json
import math
from pathlib import Path


REPORT = (Path(__file__).resolve().parents[2]
          / "prime-candidate-shortcut/20261215/deep-screen.json")
B1 = 2_000_000
SHIFT = 15_543


def lcm_through(bound):
    """Multiply the largest allowed power of each prime in a balanced tree."""
    sieve = bytearray([1]) * (bound + 1)
    for i in range(2, math.isqrt(bound) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytes(len(range(i*i, bound + 1, i)))
    powers = []
    for prime in range(2, bound + 1):
        if sieve[prime]:
            power = prime
            while power * prime <= bound:
                power *= prime
            powers.append(power)
    while len(powers) > 1:
        if len(powers) % 2:
            powers.append(1)
        powers = [a * b for a, b in zip(powers[::2], powers[1::2])]
    return powers[0]


def verify(control, report, lcm):
    p, q, r = control["p"], int(control["q"]), control["extra_prime"]
    if not report["lo"] <= p <= report["hi"] or not 81 < q.bit_length() < p:
        raise ValueError(f"out-of-range control for M{p}")
    if pow(2, p, q) != 1 or pow(3, q - 1, q) != 1:
        raise ArithmeticError(f"invalid divisor or base-3 period for M{p}")
    k, remainder = divmod(q - 1, 2 * p)
    if remainder or k // math.gcd(k, lcm) != r:
        raise ArithmeticError(f"unexpected residual multiplier for M{p}")
    if r != 1 and (not report["b1"] < r <= report["b2"]
                   or any(r % d == 0 for d in range(2, math.isqrt(r) + 1))):
        raise ArithmeticError(f"invalid stage-two prime for M{p}")

    # The period check above justifies exponent reduction even for composite q.
    exponent = 2 * p * lcm
    unshifted = pow(3, exponent % (q - 1), q)
    shifted = pow(3, (exponent << SHIFT) % (q - 1), q)
    seed = 3
    for _ in range(SHIFT):
        seed = seed * seed % q
    if pow(seed, exponent % (q - 1), q) != shifted:
        raise ArithmeticError(f"shifted seed disagrees for M{p}")
    for residue in (unshifted, shifted):
        if (residue == 1) != (r == 1) or pow(residue, r, q) != 1:
            raise ArithmeticError(f"stage mismatch for M{p}")
    return dict(p=p, q=str(q), extra_prime=r, shifted_residue=str(shifted))


def main():
    raw = REPORT.read_bytes()
    report = json.loads(raw)
    controls = report["certificates"]
    if (report["b1"], report["b2"]) != (3_000_000, 3_001_777_350):
        raise ValueError("unexpected historical bounds")
    if not len({row["p"] for row in controls}) == len(controls) == report["extra_exclusions"] == 31:
        raise ValueError("expected 31 distinct historical controls")
    lcm = lcm_through(B1)
    results = [verify(row, report, lcm) for row in controls]
    direct = sum(row["shifted_residue"] == "1" for row in results)
    if direct != 9:
        raise ArithmeticError("expected nine direct hits")
    print(json.dumps(dict(source_sha256=hashlib.sha256(raw).hexdigest(),
                          historical_b1=report["b1"], historical_b2=report["b2"],
                          b1=B1, shift=SHIFT, lcm_bits=lcm.bit_length(),
                          checked=len(results), direct=direct,
                          require_extra_prime=len(results) - direct,
                          controls=results), indent=2))


if __name__ == "__main__":
    main()
