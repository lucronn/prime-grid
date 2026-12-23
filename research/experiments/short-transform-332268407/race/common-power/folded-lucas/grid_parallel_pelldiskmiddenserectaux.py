"""Signed P² endpoint and exact product bounds for cyclic checkpoints."""

from itertools import accumulate, pairwise
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat

from principal_checkpoints import exhaustive_cost

S = 136_279_841
H = 59_633_128
GAP = 110_000


def split(length, gap):
    count, tail = divmod(length, gap)
    return ([tail] if tail else []) + [gap] * count


def matrix(gaps, closing):
    """Rows for the adjacent checkpoints and the closing relation."""
    rows = []
    for i, gap in enumerate(gaps):
        row = [0] * len(gaps)
        row[i] = 2**gap
        if i == len(gaps) - 1:
            row = [x + y for x, y in zip(row, closing)]
        else:
            row[i + 1] = -1
        rows.append(row)
    return fmpz_mat(rows)


def presentation(h, s, gap):
    gaps = split(h, gap) + split(s, gap) * 2
    starts = list(accumulate(gaps, initial=0))[:-1]
    closing = [0] * len(gaps)
    closing[starts.index(h)] = 1
    closing[starts.index(h + s)] = -2
    order = ((1 << s) - 1) ** 2 << h
    assert matrix(gaps, closing).det() == order

    # A dense closing row is available for any order of the same bit length.
    for target in (order, order + 1, (1 << sum(gaps)) - 1):
        remainder = (1 << sum(gaps)) - target
        dense = [-((remainder >> t) % (1 << g)) for t, g in zip(starts, gaps)]
        assert matrix(gaps, dense).det() == target
    return order


def signed_endpoint(s, h, k):
    """Return the candidate and the result of one base-three attempt."""
    p = (1 << s) - 1
    assert h % 2 and k % 3 == 2 and k << h < p - 1
    n = 1 + ((k * p**2) << h)
    assert n % 12 == 5
    x = pow(3, k, n)
    start = h - 1
    z = x
    saved = {}
    for i in range(start + 2 * s + 1):
        if i in (start, start + s, start + s + 1, start + 2 * s):
            saved[i] = z
        if i != start + 2 * s:
            z = z * z % n
    a, b = saved[start], saved[start + s]
    signed = (a * z + saved[start + s + 1]) % n == 0
    nontrivial = (a + b) % n != 0
    assert signed == (pow(3, (n - 1) // 2, n) == n - 1)
    assert nontrivial == (pow(3, (n - 1) // (2 * p), n) != n - 1)
    return n, x, signed and nontrivial


def reduced():
    tested = primes = passed = determinants = 0
    seen = set()
    for s in (3, 5, 7, 13, 17, 19, 31):
        p = (1 << s) - 1
        assert fmpz(p).is_prime()
        for h in range(1, s - 1, 2):
            order = presentation(h - 1, s, 3)
            determinants += 4
            for k in range(2, 500, 3):
                if k << h >= p - 1:
                    break
                if h == 1 and k % 2:
                    continue
                n, x, hit = signed_endpoint(s, h, k)
                if n in seen:
                    continue
                seen.add(n)
                prime = bool(fmpz(n).is_prime())
                tested += 1
                primes += prime
                passed += hit
                if hit:
                    assert prime
                    assert pow(x, order, n) == n - 1
                    assert pow(x, 2 * order // p, n) != 1
    print(
        "distinct labels, primes, passes, determinant checks",
        tested,
        primes,
        passed,
        determinants,
    )


def small_minima():
    n, x, hit = signed_endpoint(3, 1, 2)
    assert n == 197 and x == 9 and hit
    checked = 0
    for offsets in ((0, 3), (0, 1, 3), (0, 2, 3, 4)):
        cuts = (*offsets, 6)
        gaps = sorted((b - a for a, b in pairwise(cuts)), reverse=True)
        costs = []
        for d in range(1, len(offsets)):
            upper = sum(gaps[d:])
            cost, states = exhaustive_cost(n, 2, offsets, d, upper)
            assert cost == upper
            costs.append(cost)
            checked += states
        print("offsets, exact costs", offsets, costs)
    print("BFS states", checked)


def prize():
    gaps = split(H, GAP) + split(S, GAP) * 2
    total = sum(gaps)
    count = len(gaps)
    assert total == H + 2 * S and gaps[-1] == max(gaps)
    assert S >= 4 and min(gaps) >= 16
    # (1 + 3/2^16)^count divided by (1-2^-4)^2 stays strictly below two.
    slack = (1 + arb(3) / 2**16) ** count
    assert slack < 2 * (1 - arb(1) / 16) ** 2
    assert 2 * (count + 1) * slack < 2**13
    assert (S - 1) * 2 + H + 2 > 332_192_809
    assert (2 * (S - 1) + H + 2) * arb(2).log() > 100_000_000 * arb(10).log()
    assert 3 * (2**26 - 1) + 2 < 2**28 and H + 1 + 28 < S - 1
    print("steps, checkpoints, shortest gap", total, count, min(gaps))
    ordered = sorted(gaps, reverse=True)
    for d in (1, 2, 32, 512, 2048, 3018, 3019, 3020, 3021):
        exact = sum(ordered[d:])
        print(
            "free, minimum products, shifted lower bound", d, exact, max(0, exact - 107)
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    prize()
    small_minima()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
