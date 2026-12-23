"""Find exact modular certificates for the small terminal scaling problems.

An allowed pair gives a_i + a_j - c_((i+j) mod n) = floor((i+j)/n) W.
For each mask below the proposed cost, combine these equations modulo n
to obtain 0 = W. This also rules out any solution in a larger 2-group
whose projection to Z/n has nonzero W. No induction on the sites is used.
"""

from itertools import combinations, combinations_with_replacement, count, product
from math import comb, isqrt


ORDER = 1 << 19
RADIX = 1 << 32


def certificate(n, pairs):
    """Preserve the linear combination of original equations in a trailing block."""
    rhs = 2 * n
    rows = []
    for k, (i, j) in enumerate(pairs):
        row = [0] * (rhs + 1 + len(pairs))
        row[i] += 1
        row[j] = (row[j] + 1) % n  # For n=2 a diagonal has zero input coefficient.
        row[n + (i + j) % n] = n - 1
        row[rhs] = (i + j) // n
        row[rhs + 1 + k] = 1
        rows.append(row)

    for col in range(rhs):
        # The smallest power of two dividing a nonzero entry divides all
        # entries here. Normalize only its odd cofactor, which is a unit.
        choices = [(r[col] & -r[col], k) for k, r in enumerate(rows) if r[col]]
        if not choices:
            continue
        divisor, index = min(choices)
        pivot = rows.pop(index)
        factor = pow(pivot[col] // divisor, -1, n)
        pivot = [factor * x % n for x in pivot]
        assert pivot[col] == divisor
        for k, row in enumerate(rows):
            if row[col]:
                multiplier, remainder = divmod(row[col], divisor)
                assert remainder == 0
                rows[k] = [(a - multiplier * b) % n for a, b in zip(row, pivot)]
        # A nonunit pivot has a nontrivial annihilator. Its multiple is
        # still available as a relation with zero in the current column.
        if divisor > 1:
            rows.append([x * (n // divisor) % n for x in pivot])

    for row in rows:
        if row[rhs] % 2:
            factor = pow(row[rhs], -1, n)
            return [x * factor % n for x in row[rhs + 1:]]
    raise AssertionError((n, pairs))


def check_witness(n, pairs, weights):
    """Reconstruct every coefficient directly from the unordered pairs."""
    sites = [0] * n
    outputs = [0] * n
    wraps = 0
    for (i, j), weight in zip(pairs, weights, strict=True):
        sites[i] += weight
        sites[j] += weight
        outputs[(i + j) % n] += weight
        if i + j >= n:
            wraps += weight
    assert all(x % n == 0 for x in sites + outputs)
    assert wraps % n == 1
    assert all(wraps * w % n for w in range(1, n))


def controls(n):
    # W=n allows the integer solution a_i=i, c_k=k even with zero cost.
    for i, j in combinations_with_replacement(range(n), 2):
        wrap, k = divmod(i + j, n)
        assert i + j - k == wrap * n
    # For each W, multiplying only the larger index of wrapped pairs by
    # the extra scale suffices. Track which indices use both copies.
    for w in range(1, n):
        scales = [set() for _ in range(n)]
        for i, j in combinations_with_replacement(range(n), 2):
            shift = w if j >= n - i else 0
            scales[i].add(0)
            scales[j].add(shift)
            assert shift == ((i + j) // n) * w
        assert [i for i, s in enumerate(scales) if len(s) == 2] == list(range(n // 2, n))


def masks(n):
    controls(n)
    total = 0
    for cost in range((n + 1) // 2):
        # Slots 0..n-1 are charged sites, n..2n-1 are exceptional rows.
        for charged in combinations(range(2 * n), cost):
            singles = [i for i in range(n) if i not in charged]
            pairs = [(i, j) for i, j in combinations_with_replacement(singles, 2)
                     if n + (i + j) % n not in charged]
            if n > 1:  # Every W is divisible by 1.
                check_witness(n, pairs, certificate(n, pairs))
            total += 1
    assert total == sum(comb(2 * n, k) for k in range((n + 1) // 2))
    print("n, strict masks, excluded nonzero W cases", n, total, total * (n - 1))


def menu(q):
    """Give both signs, both directions and the units for free."""
    assert RADIX // (q - 1) == 3
    scales = {1, *(j * pow(RADIX, -1, q) % q for j in range(1, 5))}
    return {sign * pow(x, direction, q) % q
            for x in scales for sign, direction in product((-1, 1), repeat=2)}


def fields():
    primes = [q for q in range(1_103_626_241, 810_024_960, -ORDER)
              if all(q % d for d in range(3, isqrt(q) + 1, 2))]
    assert len(primes) == 64
    assert [(q - 1) // ORDER for q in primes[:6]] == [2105, 2102, 2097, 2090, 2084, 2081]
    eligible = []
    for q in primes:
        seed = next(a for a in count(2) if pow(a, q // 2, q) == q - 1)
        w = pow(seed, (q - 1) // ORDER, q)
        assert pow(w, ORDER // 2, q) == q - 1
        # All primitive roots of this order are odd powers of w. The
        # eighth-power criterion gives the same answer for each of them.
        for signed in (w, -w):
            possible = pow(signed, (q - 1) // 8, q) == 1
            assert possible == ((q - 1) % (ORDER * 8) == 0)
        if possible:
            eligible.append(q)
        if q == primes[2]:
            assert pow(w, q // 2, q) == q - 1
            assert all(pow(t, q // 2, q) == 1 for t in menu(q) | {2, 3, RADIX})
    assert not set(eligible).intersection(primes[:6]) and len(eligible) == 7
    print("Fields admitting eighth roots of signed primitive weights", eligible)

    q = primes[0]
    cheap = menu(q)
    # A quotient ab/(cd) has order four iff (ab)^2 + (cd)^2 vanishes.
    for a, b, c, d in product(cheap, repeat=4):
        assert ((a * b) ** 2 + (c * d) ** 2) % q
    print("Largest field and order-four quotient exclusions", q, len(cheap) ** 4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    for size in (1, 2, 4, 8):
        masks(size)
    fields()
