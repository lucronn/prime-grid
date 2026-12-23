"""Test machine-word exponent checkpoints using two extra order witnesses."""

from hashlib import sha256
from math import lcm, prod
from pathlib import Path
from time import process_time

import numpy as np

from shared import probable_prime
from smooth import DEGREE, LOW, ORDER, PRIMES, STOP, algebraic_bases
from smooth_witness import MAX_T, PAIRS, check_rank, member, order_witness
from structure import progression_primes


POWERS = (9, 5, 7, 13, 17, 97, 241, 257, 673)
R = (1 << 48) - 1
DIGEST = "79efe2292b878364170cd3a23927e22caec25f1c4661a5fd5b75a2381bbe12ba"


def dyadic_matrix(rows):
    """Parity of logs of odd primes, x, and the log of 2 divided by two."""
    matrix = []
    for q, _, x in rows:
        half = (q - 1) // 2
        signs = [pow(p, half, q) for p in (*PRIMES, x)]
        signs.append(pow(2, half // 2, q))
        assert all(s in (1, q - 1) for s in signs)
        matrix.append([int(s != 1) for s in signs])
    return np.array(matrix, dtype=np.int64)


def covers(q, power):
    """Sufficient condition for power to divide the order of 3 at prime q."""
    p = 3 if power == 9 else power
    return (q - 1) % power == 0 and pow(3, (q - 1) // p, q) != 1


def additional_row(ell, trial, excluded):
    for j in range(1, 4097):
        q = ORDER * ell * j + 1
        if q <= 1 << 38 or not probable_prime(q) or not covers(q, ell):
            continue
        base = order_witness(q, (ell,))
        x = member(q, base, trial, excluded)
        if x is not None:
            return q, base, x
    raise ArithmeticError(f"No fresh witness found for {ell}")


def check_dyadic_lifts(rows):
    matrix = dyadic_matrix(rows)
    assert check_rank(matrix, 2) == 98
    # Having proved D | f, remove x. The rows at level 24 allow a
    # further lift for every small prime. At level 25 we need only 2,3.
    for level in (24, 25):
        keep = [(q - 1) % (1 << level) == 0 for q, _, _ in rows]
        subset = np.delete(matrix[keep], -2, axis=1)
        rank = check_rank(subset, 2)
        assert rank == {24: 97, 25: 94}[level]
        assert check_rank(subset[:, [0, -1]], 2) == 2
        print("Level, rows, rank without x:", level, len(subset), rank)


def bounds(moduli):
    product = prod(moduli)
    period = lcm(*(next(k for k in range(1, p) if pow(2, k, p) == 1)
                   for p in moduli))
    assert prod(POWERS) == R and period > MAX_T and period % 48 == 0
    print("P, P*D/2, order of 2 at P:", product, product * DEGREE, period)
    for width, shift in ((64, 23), (68, 23), (69, 24), (70, 25)):
        # e3 = 2^shift * z. Each t-shift modulo 48 fixes at most one signed z.
        limit = 1 << (width - shift)
        assert product << (shift - 1) > 1 << width and R > 2 * limit

        def small_lift(t):
            z = (pow(2, t - shift, R) + R // 2) % R - R // 2
            if abs(z) < limit and pow(2, t - shift, product) == z % product:
                return z << shift
            return None

        for k in range(48):
            z = ((1 << k) + R // 2) % R - R // 2
            if abs(z) < limit:
                assert z == 1 << k and k < width - shift
        # The only remaining offsets are k modulo the period at P.
        assert small_lift(width - 1) == 1 << (width - 1)
        assert small_lift(width) is None
        assert small_lift(shift + period) == 1 << shift
        print("Width, last admitted t, first excluded t:", width, width - 1, width)


def main():
    start = process_time()
    content = Path(__file__).with_name("smooth_certificates.txt").read_bytes()
    assert sha256(content).hexdigest() == DIGEST
    rows = [tuple(map(int, line.split())) for line in content.splitlines()]
    assert len(rows) == 389
    check_dyadic_lifts(rows)
    trial = progression_primes(ORDER, 1 << 38)
    excluded = algebraic_bases()
    excluded.update(x for _, _, x in rows)
    for power in POWERS:
        q = next((q for q, _, _ in rows if covers(q, power)), None)
        if q is None:
            assert power in (257, 673)
            q, base, x = additional_row(power, trial, excluded)
            excluded.add(x)
            rows.append((q, base, x))
            print("Added q, base, x:", q, base, x)
        print("Order multiple, witness q:", power, q)
    assert len({q for q, _, _ in rows}) == len({x for _, _, x in rows}) == len(rows) == 391
    bounds([p for pair in PAIRS for p in pair])
    raw = STOP - LOW - (STOP - 1) // 3 + (LOW - 1) // 3
    removed_cap = DEGREE * sum((STOP - LOW + p - 1) // p for p in trial)
    minimum = raw - removed_cap - 609
    print("Raw, survivors at least:", raw, minimum)
    print("Rows / survivors, all root classes / survivors at most:",
          len(rows) / minimum, len(rows) * DEGREE / minimum)
    print("CPU seconds:", process_time() - start)


if __name__ == "__main__":
    main()
