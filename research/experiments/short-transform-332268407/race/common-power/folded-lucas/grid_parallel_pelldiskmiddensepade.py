"""A folded Proth seed by two consecutive Hermite–Padé relations."""

from math import comb, factorial, prod
from statistics import median
from time import process_time_ns

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_parallel_pelldiskmiddensejointtest import BATCH, WRITES, square_roots


def last_two(node, others, m, scale, intercept, modulus):
    """Last two scaled Taylor coefficients from W B h' = C h."""
    x = fmpz_poly([0, 1])
    linear = x + node
    factor = fmpz_poly([1])
    for other in others:
        factor = (factor * (linear - other)) % modulus
    b = (linear * factor) % modulus
    c = (-intercept * factor - m * scale * linear * factor.derivative()) % modulus
    width = len(others) + 1
    step = scale * b[0] % modulus
    powers = [fmpz(1)]
    for _ in range(width - 1):
        powers.append(powers[-1] * step % modulus)
    terms = [fmpz(1)]
    for n in range(1, m):
        total = fmpz(0)
        falling = 1
        for offset in range(min(n, width)):
            k = n - 1 - offset
            weight = c[offset] - scale * k * b[offset + 1]
            total += weight * falling * powers[offset] * terms[-1 - offset]
            falling *= k
        terms.append(total % modulus)
        if len(terms) > max(2, width):
            terms.pop(0)
    return terms[-1], (m - 1) * step * terms[-2] % modulus


def vandermonde(nodes, modulus):
    result = fmpz(1)
    for i, node in enumerate(nodes):
        for smaller in nodes[:i]:
            result = result * (node - smaller) % modulus
    return result


def relations(scale, intercept, degree, m, a, modulus):
    """Construct both polynomials without division in the residue ring."""
    ratio = pow(a, 30, modulus)
    nodes = [pow(ratio, i, modulus) for i in range(degree + 1)]
    first, second = [], []
    for i, node in enumerate(nodes):
        others = nodes[:i] + nodes[i + 1 :]
        end, prior = last_two(node, others, m, scale, intercept, modulus)
        omitted = (-1) ** (degree - i) * vandermonde(others, modulus)
        multiplier = pow(omitted, 2 * m - 1, modulus)
        multiplier *= pow(a, (degree - i) * (1 + 30 * (m - 1)), modulus)
        multiplier %= modulus
        first.append(multiplier * end % modulus)
        second.append(multiplier * (node * end + prior) % modulus)
    return fmpz_poly(first), fmpz_poly(second)


def choose(first, second, modulus):
    """Use the second relation wherever the first vanishes at a prime label."""
    divisor = modulus.gcd(first.content())
    if divisor == 1:
        return first
    return (first + (modulus // divisor) * second) % modulus


def readout(seed, rounds, modulus):
    """Exclude all powers of primes where the seed polynomial is zero."""
    bad = modulus.gcd(seed.content())
    while bad > 1:
        modulus //= bad
        bad = modulus.gcd(bad)
    if modulus == 1:
        return fmpz(1)
    for _ in range(rounds):
        seed = square_roots(seed, modulus)
    return modulus.gcd(seed(-1))


def pooled(q, labels, degree, m, prefix, audit=False):
    assert m >= 2 and labels[-1] < 1 + ((1 + 30 * ((degree + 1) * m - 2)) << q)
    modulus = prod(labels)
    a = pow(fmpz(3), 1 << prefix, modulus)
    base = fmpz(1) << q
    first, second = relations(30 * base, 1 + base, degree, m, a, modulus)
    seed = choose(first, second, modulus)
    rounds = q - 1 - prefix
    if audit:
        order = rounds + 1 - (degree.bit_length() - 1)
        assert ((1 << order) - 1) ** 2 > labels[-1]
        assert labels[0] > (degree + 1) * m and degree < 1 << rounds
        for n in labels:
            k = (n - 1) >> q
            assert k % 30 == 1 and 1 + (k << q) == n
            root = pow(fmpz(3), k << prefix, n)
            assert first(root) % n == second(root) % n == seed(root) % n == 0
            if n.is_prime():
                assert seed.content() % n
    return readout(seed, rounds, modulus)


def individual(labels):
    return prod(n for n in labels if pow(fmpz(3), (n - 1) // 2, n) == n - 1)


def check_transition():
    # At j=1 and b=-1 the first relation vanishes identically.
    p = fmpz(61)
    a = fmpz(2)
    assert pow(a, 30, p) == p - 1
    # This separate interpolation control uses J=1 directly.
    x = fmpz_poly([0, 1])
    first, second = relations(1, -1, 1, 2, a, p)
    assert first.is_zero()
    assert second(-a) % p == 0 and not second.is_zero()
    assert choose(first, second, p) == second
    # Exercise a mixed batch, including repeated factors of a bad prime.
    seed = choose(5 * (x - 1), 3 * (x - 2), fmpz(15))
    assert seed(1) % 3 == seed(2) % 5 == 0
    assert readout(7 * (x - 2), 1, fmpz(5 * 7**4)) == 5


def check_coefficients():
    """Compare with direct truncated binomial expansions over a prime field."""
    prime = fmpz(1_000_003)
    q = 24
    base = 1 << q
    a = fmpz(3)
    inverse = pow(fmpz(30 * base), -1, prime)
    address = -(1 + base) * inverse % prime
    count = 0
    for degree in (1, 2, 4, 7):
        nodes = [pow(a, 30 * i, prime) for i in range(degree + 1)]
        delta = vandermonde(nodes, prime)
        assert delta
        for m in (2, 3, 6, 13):
            scale = factorial(m - 1) * (30 * base) ** (m - 1)
            scale *= a**degree * nodes[-1] ** (m - 1) * delta ** (2 * m - 1)
            pair = relations(30 * base, 1 + base, degree, m, a, prime)
            for shift, polynomial in enumerate(pair):
                for i, node in enumerate(nodes):
                    series = fmpz_poly(
                        [
                            comb(int(address) + shift, k) * pow(node, -k, prime) % prime
                            for k in range(m)
                        ]
                    )
                    for other in nodes:
                        if other == node:
                            continue
                        local = fmpz_poly(
                            [
                                (-1) ** k
                                * comb(m + k - 1, k)
                                * pow(node - other, -m - k, prime)
                                % prime
                                for k in range(m)
                            ]
                        )
                        series = (series * local).truncate(m) % prime
                    expected = scale * node**shift * pow(a, -i, prime) * series[m - 1]
                    assert expected % prime == polynomial[i]
                    count += 1
    print("independent coefficient checks", count)


def timed(expected, action, *args):
    times = []
    for _ in range(3):
        start = process_time_ns()
        result = action(*args)
        times.append(process_time_ns() - start)
        assert result == expected
    return median(times) / 1e6


def controls():
    total = hits = nonempty = cases = 0
    distinct = set()
    masked_total = masked_hits = masked_nonempty = 0
    for q in (20, 24, 36, 52, 84, 128):
        for degree, m in ((1, 10), (2, 8), (4, 4), (4, 8), (4, 16)):
            count = (degree + 1) * m - 2
            labels = [fmpz(1 + ((1 + 30 * j) << q)) for j in range(count)]
            distinct.update(labels)
            primes = [n for n in labels if n.is_prime()]
            expected = prod(primes)
            assert individual(labels) == expected
            order = 1 + (labels[-1].bit_length() + 1) // 2
            latest = q - order - (degree.bit_length() - 1)
            assert latest > 0
            for prefix in (0, latest):
                assert pooled(q, labels, degree, m, prefix, True) == expected
                cases += 1
            total += count
            hits += len(primes)
            nonempty += bool(primes)
            if degree == 4 and m == 16:
                sample = [n for j, n in enumerate(labels) if j % 7 in (0, 2, 3)]
                goal = individual(sample)
                assert goal == prod(n for n in sample if n.is_prime())
                assert pooled(q, sample, degree, m, latest, True) == goal
                masked_total += len(sample)
                masked_hits += sum(n.is_prime() for n in sample)
                masked_nonempty += goal > 1
            if degree == 4 and m == 8:
                direct = timed(expected, individual, labels)
                early = timed(expected, pooled, q, labels, degree, m, 0)
                late = timed(expected, pooled, q, labels, degree, m, latest)
                print(
                    "q, primes, prefix, direct, early, late (ms)",
                    q,
                    len(primes),
                    latest,
                    direct,
                    early,
                    late,
                )
    print("distinct labels, primes", len(distinct), sum(n.is_prime() for n in distinct))
    print("sparse labels, primes, nonempty", masked_total, masked_hits, masked_nonempty)
    print(
        "grids, nonempty, label trials, prime occurrences, batches",
        cases // 2,
        nonempty,
        total,
        hits,
        cases,
    )


def bounds():
    degree = 4
    m = (SIZE + 2 + degree) // (degree + 1)
    assert (degree + 1) * (m - 1) < SIZE + 2 <= (degree + 1) * m
    cost = (m - 1) * (Q + 5 + (m - 1).bit_length())
    cost += 2 * degree + 48 * degree * (m - 1)
    cost += 48 * sum(i * i for i in range(degree + 1)) * (2 * m - 1)
    cost += (degree + 1) * m + 1 + 48 * degree
    print(
        "m, bits per initial coefficient at t=0, fraction of full width",
        m,
        cost,
        cost / (Q * SIZE),
    )
    for count in (BATCH, SIZE):
        print(
            "count, TB per residue, years for one slot",
            count,
            count * Q / 8e12,
            count * Q * (Q - 1) / WRITES,
        )


if __name__ == "__main__":
    ctx.threads = 1
    check_transition()
    check_coefficients()
    controls()
    bounds()
