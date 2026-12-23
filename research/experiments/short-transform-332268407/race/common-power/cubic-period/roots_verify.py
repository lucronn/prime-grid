"""Independently enumerate the possible trial primes by cofactor and 2-adic roots."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

from flint import ctx, fmpz

M = 3 * 2**21
CUTOFF = 2**36
LIMIT = 4 * 81_264_640 + 3
HERE = Path(__file__).resolve().parent


def cofactors(bound):
    # For odd t, (t²+3)/4 is odd. No prime p = 2 mod 3 can divide it:
    # (-1+t)/2 would give a nontrivial cube root of 1 mod p for odd p.
    # Also t² = -3 has no solution mod 9.
    flags = bytearray([1]) * (bound + 1)
    flags[9::9] = bytes(bound // 9)
    for d in range(2, bound + 1, 3):
        if flags[d]:
            flags[d::d] = bytes(bound // d)
    return (h for h in range(1, bound + 1, 2) if flags[h])


def roots(h):
    # q = 1 mod M iff t² = 4h - 3 mod 4Mh. Since h is odd this splits
    # into congruences modulo 2^23 and 3h. Lift the root 1 mod 4 by
    # toggling bit k-1 when bit k of the square is wrong. The four roots
    # mod 2^23 form two arithmetic progressions of step 2^22.
    target = 4 * h - 3
    r = 1
    for k in range(3, 23):
        if (r * r - target) & (1 << k):
            r += 1 << (k - 1)
    assert (r * r - target) % (1 << 23) == 0
    step = 1 << 22
    lower = isqrt(4 * h * CUTOFF - 3) + 1
    for residue in (r, step - r):
        first = lower + (residue - lower) % step
        for t in range(first, LIMIT + 1, step):
            if (t * t - target) % (3 * h) == 0:
                yield t


def validate_survivors(primes):
    screen = json.loads((HERE.parent / "leading-sparse" / "result.json").read_bytes())["screen"]
    rejected = {w for w, _ in screen["eliminated_with_divisor"]}
    survivors = [w for w in range(screen["w_first"], screen["w_last"] + 1, screen["w_step"])
                 if w not in rejected]
    assert len(survivors) == screen["survivors"] == 94
    hits = []
    for q in primes:
        base = pow(3, screen["t"] * screen["D"], q)
        for w in survivors:
            x = base * pow(w, 2 * screen["D"], q) % q
            if (x * x - x + 1) % q == 0:
                hits.append([w, q])
    return hits


def run():
    ctx.threads = 1
    h_max = (LIMIT**2 + 3) // (4 * (CUTOFF + 1))
    assert h_max < M
    eligible = tested = 0
    primes = set()
    for h in cofactors(h_max):
        eligible += 1
        for t in roots(h):
            q, remainder = divmod(t * t + 3, 4 * h)
            assert not remainder and q > CUTOFF and q % M == 1 and t % 2
            tested += 1
            if fmpz(q).is_prime():
                primes.add(q)
    ordered = sorted(primes)
    digest = sha256(b"".join(q.to_bytes(8, "little") for q in ordered)).hexdigest()
    return dict(t_max=LIMIT, h_max=h_max, eligible_cofactors=eligible,
                primality_tests=tested, primes=len(ordered), sha256=digest,
                min_prime=ordered[0], max_prime=ordered[-1],
                hits=validate_survivors(ordered))


if __name__ == "__main__":
    report = run()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert report == json.loads(path.read_bytes())
    print(report)
