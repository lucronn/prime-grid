"""Bound exact integer reconstruction from simultaneous Mersenne residues."""

from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz


REPLAY = Path(__file__).resolve().parents[2] / "cofactor/reuse/refresh-20261218/replay.py"
TARGET = 332_268_407
LOW_BITS = 64


def archive_sets():
    """Restore hashed reports locally and repeat the verified-word selection."""
    archive = run_path(str(REPLAY))
    reports, _ = archive["restore"]()
    _, prior_depths, prior_groups = archive["catalogue"]()
    rows = archive["snapshot"].lines
    parents = set()
    for kind in ("prp", "prpcf", "ll"):
        parents.update(rows(reports[f"all-{kind}.csv.gz"]))
    unfactored = set(prior_depths) | archive["NEW"]
    words = archive["verified_tests"](reports["all-prp.csv.gz"])
    verified = {p for p, _ in words if p in unfactored}
    assert verified == prior_groups["verified"] | {archive["UPGRADED"]}
    assert verified < unfactored < parents and len(unfactored) == 3479
    assert TARGET not in parents and fmpz(TARGET).is_prime()
    assert all(fmpz(p).is_prime() for p in parents)
    assert len(parents) == 3535 and sum(parents) == 1_268_824_001_095
    assert len(verified) == 2093 and sum(verified) == 785_054_408_543
    return parents, verified


def horizon(exponents):
    """Certify the last t with 3^(2^t) below the full product, using integer bounds."""
    total = sum(exponents)
    lower = total - len(exponents)
    # 3/2 < log2(3) < 8/5, and lower < log2(product) < total.
    t = (5 * lower // 8).bit_length() - 1
    assert 8 * (1 << t) <= 5 * lower
    assert 3 * (1 << t) >= total  # lower bound at t+1
    return t


def ambiguity_check(product, target):
    """Keep leading and trailing bits and all CRT residues, vary the target word."""
    value = 3 ** (1 << 7)
    step = product << LOW_BITS
    width = step.bit_length() + target.bit_length()
    prefix = value >> width
    assert prefix > 0
    start = prefix << width
    for wanted in (0, 1, target - 1):
        index = (wanted - value) * pow(step, -1, target) % target
        other = start + (value + step * index - start) % (step * target)
        assert other >> width == prefix and other % target == wanted
        assert (other - value) % step == 0


def controls():
    """Compare Chinese remaindering and the quotient update to independent powers."""
    steps = carries = exact = pairs = 0
    targets = (17, 41, 97, 113, 257, 641, 1153, 65537, 2**17-1, 2**19-1, 641*65537)
    for size in range(1, 6):
        for exponents in combinations((3, 5, 7, 11, 13), size):
            sources = [2**p - 1 for p in exponents]
            product = prod(sources)
            weights = [(product // m) * pow(product // m, -1, m) for m in sources]
            for target in targets:
                assert gcd(product, target) == 1
                ambiguity_check(product, target)
                pairs += 1
                x, u = 3, 0
                for t in range(45):
                    crt = sum(w * pow(3, 1 << t, m) for m, w in zip(sources, weights))
                    assert x == crt % product
                    assert (x + product * u) % target == pow(3, 1 << t, target)
                    if t <= 10:
                        assert u == (3 ** (1 << t) // product) % target
                        exact += 1
                    carry, next_x = divmod(x*x, product)
                    next_u = (product*u*u + 2*x*u + carry) % target
                    assert (next_x + product*next_u) % target == pow(x + product*u, 2, target)
                    x, u = next_x, next_u
                    carries += carry != 0
                    steps += 1
    assert (pairs, steps, carries, exact) == (341, 15_345, 13_167, 3_751)
    print("source-target pairs, steps, nonzero carries, exact quotients", pairs, steps, carries, exact)


def main():
    started = process_time()
    parents, verified = archive_sets()
    target_t = horizon({TARGET})
    assert target_t == 27
    for name, pool, expected in (("all", parents, 39), ("verified", verified, 38)):
        t = horizon(pool)
        assert t == expected
        digest = sha256(b"".join(p.to_bytes(4, "little") for p in sorted(pool)))
        # At t+1, even after fixing this prefix, the interval spans P*N*2^64.
        leading = 3 * (1 << t) - sum(pool) - TARGET - LOW_BITS
        assert leading > 0
        print(name, "count, sum, t, extra, leading bits", len(pool), sum(pool), t, t-target_t, leading)
        print("sorted exponents, little-endian uint32 SHA-256", digest.hexdigest())
    controls()
    print("CPU seconds inside main", round(process_time() - started, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
