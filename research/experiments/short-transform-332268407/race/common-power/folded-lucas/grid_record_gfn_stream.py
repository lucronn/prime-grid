"""Reuse a Proth-product Fermat chain to generate all the order witnesses."""

from fractions import Fraction
from itertools import product
from math import gcd, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_record_gfn import RECORDS, verify
from grid_strip_holdout import small_primes

ALL = sorted(RECORDS, reverse=True)
GROUP = ALL[10:18]
OTHER = ALL[:10] + ALL[18:]


def binary(exponent):
    assert exponent > 0
    return exponent.bit_length() + exponent.bit_count() - 2


def proth_cost(rows):
    return sum(e + binary(k) + 1 for e, k in rows)


class Arithmetic:
    """Count products, optionally checking huge squaring runs in a small prime field."""

    def __init__(self, modulus, small_field=False):
        self.n = modulus
        self.small_field = small_field
        self.cost = 0
        if small_field:
            assert fmpz(modulus).is_prime()

    def multiply(self, a, b):
        self.cost += 1
        return a*b % self.n

    def power(self, x, k):
        self.cost += binary(k)
        return pow(x, k, self.n)

    def squares(self, x, length):
        assert length >= 0
        self.cost += length
        if self.small_field:
            assert x != 0
            return pow(x, pow(2, length, self.n-1), self.n)
        return pow(x, 1 << length, self.n)

    def ones(self, x, length):
        """x raised to a string of length one-bits by doubling the string."""
        if length == 1:
            return x
        half = length // 2
        lower = self.ones(x, half)
        value = self.multiply(self.squares(lower, half), lower)
        if length % 2:
            value = self.multiply(self.squares(value, 1), x)
        return value

    def correction(self, x, k, delta, b):
        """x^(k*2^delta-b), using positive powers only."""
        tail = b.bit_length()
        if delta <= tail:
            return self.power(x, (k << delta) - b)
        repunit = self.ones(x, delta-tail)
        head = self.power(repunit, k)
        if k > 1:
            head = self.multiply(head, self.power(x, k-1))
        return self.multiply(self.squares(head, tail), self.power(x, (1 << tail)-b))


def screen(ops, x, rows, w):
    """Store powers on the last ordinary pass. No extra products in this phase."""
    prefix = []
    taps = {}
    # At stage j the scale on witness i contains 2^shift[i].
    shift = [0] * len(rows)
    for j, (e, k) in enumerate(rows):
        prefix.append(x)
        requests = [(shift[i], i) for i in range(j-1)]
        if j + 1 < len(rows):
            requests.append((rows[j+1][0], j))
        position = 0
        step = x
        for offset, i in sorted(requests):
            assert position <= offset <= e
            step = ops.squares(step, offset-position)
            taps[i, j] = step
            position = offset
        step = ops.squares(step, e-position)
        x = ops.multiply(x, ops.power(step, k))
        for i in range(j-1):
            shift[i] += rows[i][0] - e
    return ops.power(x, w), x, prefix, taps


def recover(ops, rows, w, checkpoint):
    """Read each witness independently after the screen succeeds."""
    _, last, prefix, taps = checkpoint
    results = []
    for i, (e, k) in enumerate(rows):
        z = prefix[i]
        if i+1 < len(rows):
            z = ops.multiply(z, ops.power(taps[i, i], rows[i+1][1]))
        scale = 1
        for j in range(i+2, len(rows)):
            shift, coefficient = rows[j]
            adjusted = ops.correction(z, k, e-shift, coefficient)
            term = ops.power(taps[i, j], coefficient*scale)
            z = ops.multiply(adjusted, term)
            scale *= k
        results.append(ops.power(z, w))
    if w > 1:
        results.append(last)
    return results


def tree_cost(rows):
    if len(rows) <= 1:
        return 0
    mid = len(rows)//2
    return proth_cost(rows) + tree_cost(rows[:mid]) + tree_cost(rows[mid:])


def check_order(n, rows, u):
    """Check a supplied order-S^4 residue. Split exclusion is verified separately."""
    ops = Arithmetic(n)
    x = u
    for _ in range(3):
        for e, k in rows:
            step = ops.squares(x, e)
            x = ops.multiply(x, ops.power(step, k))
    checkpoint = screen(ops, x, rows, 1)
    if checkpoint[0] != 1:
        return False
    zs = recover(ops, rows, 1, checkpoint)
    combined = zs[0]-1
    for z in zs[1:]:
        combined = ops.multiply(combined, z-1)
    return gcd(combined, n) == 1


def full_parameters():
    rows = ALL
    total = proth_cost(rows)
    # The first modulus has an odd-order subgroup of large prime size. The
    # other probes also exercise powers in even-order and mixed-order groups.
    for q in (1_000_000_007, 998_244_353, 1_000_000_009, 2**61-1):
        for w in (1, 1_073_741_789):
            ops = Arithmetic(q, small_field=True)
            x = 37
            check = screen(ops, x, rows, w)
            base = ops.cost
            assert base == total + binary(w)
            ys = recover(ops, rows, w, check)
            # Compute the complementary products directly, independently of the recurrence.
            factors = [(1+k*pow(2, e, q-1)) % (q-1) for e, k in rows]
            assert check[0] == pow(x, w*prod(factors), q)
            for i, (e, k) in enumerate(rows):
                d = prod(k*pow(2, e-t, q-1) for t, _ in rows[i+2:])
                expected = w*d*prod(factors[:i]+factors[i+1:])
                assert ys[i] == pow(x, expected, q)
            if w > 1:
                assert ys[-1] == pow(x, prod(factors), q)
            if q == 1_000_000_007:
                setup = 4 + 3*base
                print("w, screen, extra, end to end", w, setup+base, ops.cost-base, setup+ops.cost)
                print("Saved prefix and tap counts", len(check[2]), len(check[3]))
    print("One pass, complementary tree, tree total with one final power check",
          total, tree_cost(rows), 4+3*total+tree_cost(rows)+min(proth_cost([r]) for r in rows))


def split_exclusion():
    """Verify one rational bound for all multipliers, using only the known factors."""
    d = prod(1+(fmpz(k) << e) for e, k in GROUP)**4
    k0 = 16*prod(1+(fmpz(k) << e) for e, k in OTHER)**4
    quotient, remainder = divmod(k0, d)
    assert d.bit_length() == 115_377_726 and quotient.bit_length() == 101_437_380
    # Find a short approximation with leading bits. Check it against the exact integers.
    shift = d.bit_length()-640
    fraction = Fraction(int(remainder >> shift), int(d >> shift)).limit_denominator(2**192)
    m, h = fraction.numerator, fraction.denominator
    assert gcd(m, h) == 1 and 2**121 < h < 2**192
    assert abs(h*remainder - m*d)*h < d
    assert d > 2*h*((quotient+1)*2**120 + 1)
    print("D and quotient bits, rational numerator and denominator",
          d.bit_length(), quotient.bit_length(), m, h)


def reduced_parameters():
    total = proth_cost(GROUP)
    print("Eight factor pass, tree and one final check",
          total, tree_cost(GROUP)+min(proth_cost([r]) for r in GROUP))
    for q in (1_000_000_007, 998_244_353, 1_000_000_009, 2**61-1):
        for w in (1, 5, 1_073_741_789):
            ops = Arithmetic(q, small_field=True)
            # Directly reduce the initial power and the reference outputs in this field.
            factors = [(1+k*pow(2, e, q-1)) % (q-1) for e, k in GROUP]
            b = prod(1+k*pow(2, e, q-1) for e, k in OTHER)
            start = (2*b*w)**4 * prod(factors)**3
            x = pow(3, start, q)
            check = screen(ops, x, GROUP, 1)
            assert ops.cost == total and check[0] == pow(3, start*prod(factors), q)
            ys = recover(ops, GROUP, 1, check)
            for i, (e, k) in enumerate(GROUP):
                z = prod(k*pow(2, e-t, q-1) for t, _ in GROUP[i+2:])
                assert ys[i] == pow(3, start*z*prod(factors[:i]+factors[i+1:]), q)
            extra = ops.cost-total
            assert extra == 85_941
            if q == 1_000_000_007:
                full = 4+4*(proth_cost(ALL)+binary(w))
                print("w, screen, extra including gcd product, end to end, prefix and tap count",
                      w, full, extra+7, full+extra+7, len(check[2])+len(check[3]))


def controls():
    choices = []
    for e in (28, 20, 12):
        choices.append([(e,k) for k in range(1, 256, 2) if fmpz(1+(k << e)).is_prime()][:5])
    tried = primes = proved = failures = powers = 0
    reduced = below_sqrt = 0
    for rows in product(*choices):
        factors = [1+(k << e) for e,k in rows]
        for w in (1, 3, 5, 7, 11, 13, 17, 19):
            all_factors = factors + ([w] if w > 1 else [])
            r = prod(all_factors)
            assert (2*r).bit_length() < 2**(12-3)
            n = 1 + (2*r)**4
            prime = bool(fmpz(n).is_prime())
            tried += 1
            primes += prime
            ops = Arithmetic(n)
            x = pow(3, 16*r**3, n)
            checkpoint = screen(ops, x, rows, w)
            assert ops.cost == proth_cost(rows) + binary(w)
            assert checkpoint[0] == pow(3, n-1, n)
            # Drop the largest record and w. Exact quotient/remainder at these sizes.
            s = factors[1]*factors[2]
            d = s**4
            quotient, remainder = divmod((2*w*factors[0])**4, d)
            assert remainder > quotient + 1
            below_sqrt += d*d < n
            supplied = pow(3, (n-1)//d, n)
            accepted = check_order(n, rows[1:], supplied)
            assert accepted == prime
            reduced += accepted
            # Deliberately exercise the recurrence on failures as well as successes.
            zs = recover(ops, rows, w, checkpoint)
            original = [pow(x, r//p, n) for p in all_factors]
            for i, p in enumerate(all_factors):
                d = 1
                if i < len(rows):
                    e, k = rows[i]
                    d = prod(k << (e-t) for t, _ in rows[i+2:])
                assert gcd(d, p) == 1
                assert zs[i] == pow(original[i], d, n)
                powers += 1
            if checkpoint[0] != 1:
                assert not prime
                failures += 1
                continue
            good = verify(n, all_factors, zs)
            assert good == verify(n, all_factors, original)
            assert not good or prime
            proved += good
    print("Labels, primes, proved by base 3, failed screen, matching powers",
          tried, primes, proved, failures, powers)
    print("Reduced proof successes and cases below square root", reduced, below_sqrt)


def eight_prime():
    """A real eight-input certificate with D below the square root of N."""
    rows = [(31,351), (30,283), (29,261), (28,331), (27,261), (26,307), (25,275), (24,291)]
    factors = [1+(k << e) for e, k in rows]
    assert all(fmpz(p).is_prime() for p in factors)
    others = list(small_primes(300))[1:] + [1381]
    assert all(fmpz(p).is_prime() for p in others)
    s = prod(factors)
    n = fmpz(1+(2*s*prod(others))**4)
    d = s**4
    quotient, remainder = divmod((n-1)//d, d)
    assert d*d < n and remainder > quotient+1
    u = pow(fmpz(3), (n-1)//d, n)
    assert check_order(n, rows, u)
    assert not check_order(n, rows, 1)
    assert not check_order(n, rows, 0)
    for p in factors:
        assert not check_order(n, rows, pow(u, p, n))
    # Independent Pocklington proof with a different base and disjoint factors.
    assert (n-1) % (prod(others)**4) == 0
    assert pow(fmpz(2), n-1, n) == 1
    good = [p for p in others if gcd(pow(fmpz(2), (n-1)//p, n)-1, n) == 1]
    assert prod(good)**8 > n
    print("Prime bits, D bits, independent factors and known order bits",
          n.bit_length(), d.bit_length(), len(good), (prod(good)**4).bit_length())
    return n


def tree(x, rows, n):
    if len(rows) == 1:
        return [x]
    mid = len(rows)//2
    left, right = rows[:mid], rows[mid:]

    def advance(part):
        y = x
        for e, k in part:
            y = pow(y, 1+(k << e), n)
        return y

    return tree(advance(right), left, n) + tree(advance(left), right, n)


def timing(n):
    # Use direct modular powers, no reduction by n-1 in either algorithm.
    # Shorten the shared high bits of the eight exponents for timing only.
    rows = [(e//64, k) for e, k in GROUP]
    assert all(rows[i][0] > rows[i+1][0] for i in range(len(rows)-1))
    assert all((k << (e-t)) > b for i, (e,k) in enumerate(rows) for t,b in rows[i+2:])
    ordinary, streamed = [], []
    for base in (13, 17, 29):
        x = fmpz(base)
        start = process_time()
        ys = tree(x, rows, n)
        e, k = rows[-1]
        endpoint = pow(ys[-1], 1+(k << e), n)
        ordinary.append(process_time()-start)
        start = process_time()
        ops = Arithmetic(n)
        check = screen(ops, x, rows, 1)
        zs = recover(ops, rows, 1, check)
        streamed.append(process_time()-start)
        assert check[0] == endpoint
        for i, (e, k) in enumerate(rows):
            d = prod(k << (e-t) for t, _ in rows[i+2:])
            assert zs[i] == pow(ys[i], d, n)
    print("Reduced final stage median seconds, tree, stream, ratio",
          median(ordinary), median(streamed), median(ordinary)/median(streamed))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    full_parameters()
    split_exclusion()
    reduced_parameters()
    controls()
    timing(eight_prime())
    print("CPU seconds", round(process_time()-start, 3))
