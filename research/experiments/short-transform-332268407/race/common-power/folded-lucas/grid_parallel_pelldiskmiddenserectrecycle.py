"""Audit whether archived v2 proof powers can supply the common grid power."""

import gzip
import json
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import pairwise, product
from pathlib import Path

from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import A
from grid_parallel_pelldiskmiddenserectcatalog import survivors

PAGES = Path(__file__).resolve().parents[2] / "cofactor/projections"
BASE_BITS = 32
CHALLENGE_BITS = 64


def layouts():
    """Use the same payload-size test as the earlier proof-layout inventory."""
    seen = set()
    found = set()
    for name, source in json.loads((PAGES / "audit.json").read_bytes())[
        "sources"
    ].items():
        if not name.startswith("proof-"):
            continue
        raw = gzip.decompress((PAGES / (name + ".gz")).read_bytes())
        assert sha256(raw).hexdigest() == source["sha256"]
        for key, record in json.loads(raw)["results"].items():
            p = int(key)
            assert p not in seen and p > 11 and fmpz(p).is_prime()
            seen.add(p)
            for result in record["prp"]:
                if result["prp_prp_base"] != "3":
                    continue
                for cert in result["certs"]:
                    if (
                        cert["num_known_factors"] != "0"
                        or cert["proof_partial_power"] is not None
                    ):
                        continue
                    depth = int(cert["proof_power"] or 0)
                    size = int(cert["proof_filesize"] or 0)
                    groups, header = divmod(size, (depth + 1) * ((p + 7) // 8))
                    if 1 <= depth <= 12 and groups in (1, 2) and 0 < header < 128:
                        found.add((p, groups, depth))
    assert len(seen) == 2661 and len(found) == 2152
    assert len({p for p, _, _ in found}) == 2144
    return found


def spans(p, groups, depth):
    """Yield the initial binary shift and the successive rounded half-spans."""
    length = p // groups
    steps = [(length + (1 << j) - 1) >> j for j in range(1, depth + 1)]
    for index in range(groups):
        yield p % groups + index * length, steps


def expansion(start, steps):
    """Each term gives its power-of-two shift and number of challenge factors."""
    terms = [(start, 0)]
    for span in steps:
        shifted = [(t + span, factors) for t, factors in terms]
        terms = [(t, factors + 1) for t, factors in terms] + shifted
    return terms


def audit():
    records = layouts()
    # A preimage of 5^u has order divisible by at least 2^(A-BASE_BITS).
    # Every source unit has order with two-part at most 2^floor(p/4).
    usable = [(p, g, d) for p, g, d in records if p // 4 >= A - BASE_BITS]
    assert len(usable) == len({p for p, _, _ in usable}) == 105
    assert min(p // 4 for p, _, _ in usable) >= A
    print("Layouts and exponents passing the necessary bound", len(usable))
    maximum = (0,)
    low_terms = 0
    for p, groups, depth in usable:
        for start, steps in spans(p, groups, depth):
            # The unused endpoint exponents are multiples of 2^A.
            assert start + p // groups >= A
            terms = sorted(expansion(start, steps))
            assert len(terms) == 1 << depth
            assert all(b[0] - a[0] > 2048 for a, b in pairwise(terms))
            for t, factors in terms:
                if t < A:
                    maximum = max(
                        maximum,
                        (t + CHALLENGE_BITS * factors, t, factors, p, groups, depth),
                    )
                    low_terms += 1
    assert low_terms == 30639
    assert maximum == (166080459, 166080139, 5, 704207281, 1, 11)
    # The unique leading term of any one group dominates the sum of all others.
    # Every supplied exponent modulo 2^A has a signed representative < 2^(M+1).
    bound = A - 1 - maximum[0]
    assert bound == 15946
    print("Low terms, maximum", low_terms, maximum)
    print("Depth at u=1 and abs(u)<=2^32", bound, bound - BASE_BITS)
    with redirect_stdout(StringIO()):
        rows = survivors()
    singles = sum(row & 1 for row in rows)
    covered = sum(row.bit_count() for row in rows) - singles
    assert (singles, covered) == (449, 5560153)
    print("Column zero and other survivors", singles, covered)


def controls():
    """Check all folds with two-bit challenges and the projection on small primes."""
    checks = 0
    for p, groups in product((37, 59, 83), (1, 2)):
        for start, steps in spans(p, groups, 3):
            for challenges in product(range(4), repeat=3):
                running = 1 << start
                for index, span in enumerate(steps):
                    midpoint = running << span
                    running = midpoint + running * challenges[index]
                    expanded = 0
                    for mask, (shift, _) in enumerate(
                        expansion(start, steps[: index + 1])
                    ):
                        term = 1 << shift
                        for bit in range(index + 1):
                            if not (mask >> bit & 1):
                                term *= challenges[bit]
                        expanded += term
                    assert running == expanded
                    for cutoff in (6, 10, 14, 18, 22):
                        upper = sum(
                            1 << (t + 2 * h)
                            for t, h in expansion(start, steps)
                            if t < cutoff
                        )
                        for e in (running, midpoint):
                            assert e % (1 << cutoff) <= upper
                            checks += 1
    assert checks == 17280
    primes = 0
    for base in range(6, 42, 4):
        for i, j in product(range(1, 5), range(5)):
            a, b = base + 4 * i, 5 + 4 * j
            n = (3**b << a) + 1
            if not fmpz(n).is_prime():
                continue
            primes += 1
            assert pow(5, (n - 1) // 2, n) == n - 1 and pow(5, (n - 1) // 3, n) != 1
            projection = (n - 1) >> base
            shared = pow(5, (1 << (base - 1)) * 3**4, n)
            assert pow(shared, projection, n) == pow(-shared, projection, n) == n - 1
            for e in (0, 1, 2, 3, (1 << (base - 1)) - 1):
                assert pow(pow(5, e, n), projection, n) != n - 1
    assert primes
    print("Small expansion checks and prime projections", checks, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    controls()
    audit()
