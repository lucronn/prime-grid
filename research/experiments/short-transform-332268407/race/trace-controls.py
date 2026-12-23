"""Verify stage-two trace pairing on reduced residues and complete toy intervals."""
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path


D = 30
OFFSETS = (1, 7, 11, 13)
SHIFT = 15_543


def trace_pair(v1, index, n):
    """Return V_index and V_(index+1) by binary doubling, starting at (2,V1)."""
    left, right = 2, v1
    for bit in bin(index)[2:]:
        middle = (left * right - v1) % n
        if bit == "0":
            left, right = (left * left - 2) % n, middle
        else:
            left, right = middle, (right * right - 2) % n
    return left, right


def traces(a, n, first, last):
    """Jump to the first giant and advance one multiplication per giant."""
    v1 = (a + pow(a, -1, n)) % n
    values = [2, v1]
    for j in range(2, max(OFFSETS) + 1):
        values.append((v1 * values[j-1] - values[j-2]) % n)
    babies = {d: values[d] for d in OFFSETS}
    step, _ = trace_pair(v1, D, n)
    prev, current = trace_pair(step, first - 1, n)
    for m in range(first, last + 1):
        yield m, current, babies
        prev, current = current, (step * current - prev) % n


def direct(a, j, n):
    return (pow(a, j, n) + pow(a, -j, n)) % n


def check_history(report):
    if (report["b1"], report["shift"]) != (2_000_000, SHIFT):
        raise ValueError("unexpected seed or stage-one bound")
    direct_hits, paired = [], []
    for control in report["controls"]:
        p, q, r = control["p"], int(control["q"]), control["extra_prime"]
        a = int(control["shifted_residue"])
        if pow(2, p, q) != 1 or pow(a, r, q) != 1:
            raise ArithmeticError(f"bad input for M{p}")
        if r == 1:
            if a != 1:
                raise ArithmeticError(f"missed stage-one factor of M{p}")
            direct_hits.append(p)
            continue
        m = (r + D // 2) // D
        offset = r - m * D
        if abs(offset) not in OFFSETS or gcd(a - 1, q) != 1 or r <= report["b1"]:
            raise ArithmeticError(f"invalid stage-two control for M{p}")
        # Start one giant early so the desired term uses the recurrence.
        for j, giant, babies in traces(a, q, m - 1, m + 1):
            if giant != direct(a, j * D, q):
                raise ArithmeticError(f"giant trace mismatch for M{p}")
            if j == m:
                if any(babies[d] != direct(a, d, q) for d in OFFSETS):
                    raise ArithmeticError(f"baby trace mismatch for M{p}")
                if giant != babies[abs(offset)] or pow(a, m * D - offset, q) == 1:
                    raise ArithmeticError(f"incorrect paired hit for M{p}")
        paired.append(dict(p=p, extra_prime=r, giant_index=m, signed_offset=offset))
    if (len(direct_hits), len(paired)) != (9, 22):
        raise ArithmeticError("historical control counts changed")
    return dict(stage_one=direct_hits, stage_two=paired)


def interval(n, p, expected_gcd, expected_split):
    """Check every prime in (15,135], including collisions within a pair."""
    a = pow(3, (2 * p * lcm(*range(1, 16))) << SHIFT, n)
    if gcd(a - 1, n) != 1:
        raise ArithmeticError("toy interval entered with a stage-one hit")
    primes = {r for r in range(16, 136) if all(r % d for d in range(2, isqrt(r) + 1))}
    covered = set()
    pairs = []
    product = 1
    for m, giant, babies in traces(a, n, 1, 4):
        for d, baby in babies.items():
            lo, hi = m * D - d, m * D + d
            selected = primes.intersection((lo, hi))
            if not selected:
                continue
            covered.update(selected)
            delta = (giant - baby) % n
            # A^(mD) (V_(mD) - V_d) = (A^(mD-d) - 1) (A^(mD+d) - 1).
            both = (pow(a, lo, n) - 1) * (pow(a, hi, n) - 1)
            if (pow(a, m * D, n) * delta - both) % n:
                raise ArithmeticError("trace identity failed")
            product = product * delta % n
            pairs.append((delta, lo, hi))
    direct_product = 1
    for prime in primes:
        direct_product = direct_product * (pow(a, prime, n) - 1) % n
    g = gcd(product, n)
    if covered != primes or g != expected_gcd or g != gcd(direct_product, n):
        raise ArithmeticError("interval mismatch")
    # A batch GCD of n is inconclusive. Replay pairs and split signs if needed.
    split = set()
    if g == n:
        for delta, lo, hi in pairs:
            part = gcd(delta, n)
            if part == n:
                for r in (lo, hi):
                    factor = gcd(pow(a, r, n) - 1, n)
                    if 1 < factor < n:
                        split.add(factor)
            elif part > 1:
                split.add(part)
    if split != expected_split:
        raise ArithmeticError("bad degenerate-batch recovery")
    return dict(n=str(n), p=p, primes=len(primes), pairs=len(pairs),
                batch_gcd=str(g), recovered=sorted(split))


def main():
    raw = Path(__file__).with_name("control-results.json").read_bytes()
    history = check_history(json.loads(raw))
    examples = {
        "mersenne": interval(2**79 - 1, 79, 2687, set()),
        "no_hit": interval(347 * 359, 79, 1, set()),
        "different_pairs": interval(47 * 59, 79, 47 * 59, {47, 59}),
        "opposite_signs": interval(47 * 149, 79, 47 * 149, {47, 149}),
        "inconclusive": interval(47 * 139, 79, 47 * 139, set()),
    }
    print(json.dumps(dict(source_sha256=sha256(raw).hexdigest(), D=D, shift=SHIFT,
                          b1=2_000_000, history=history, toy_b1=15, toy_b2=135,
                          examples=examples), indent=2))


if __name__ == "__main__":
    main()
