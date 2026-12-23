"""Read complementary prime positions from one Hasse tail, and test its complexity."""
from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_mat

from grid_circle_certified import discriminant_allows_prime
from grid_radial_common import WHEEL
from grid_radial_common_density import BATCHES, N, STEP_BITS
from grid_radial_crowd import SEED, divisors, visible


def tail_values(t, x):
    """Compute all requested C_R without using any primality flags."""
    values = [i**t for i in range(t+1)]
    terms = []
    for j in range(t+1):
        # The subtraction order directly gives the signed binomial transform.
        if j >= x:
            terms.append(Fraction(values[0], j+1))
        values = [a-b for a, b in zip(values, values[1:])]
    subtotal = Fraction()
    tails = {t+1: subtotal}
    for j in range(t, x-1, -1):
        subtotal += terms[j-x]
        tails[j] = subtotal
    return tails


def read_position(t, x, value):
    """Recover the sum of complementary divisors using one fractional window."""
    cap = t//x
    scale = 1 << (2*t).bit_length()
    # Leave space for the fractional part to round up.
    width = (scale*cap//x+1).bit_length()
    y = (-(value*scale//1)) % (1 << width)
    return (2*t*y+scale)//(2*scale)


def locate(t, x, tail):
    """The first nonempty prefix in complementary-divisor order."""
    def any_up_to(bound):
        cutoff = max(x, (t+bound-1)//bound)
        return read_position(t, x, tail(cutoff)) > 0

    lo, hi = 0, t//x
    if not any_up_to(hi):
        return None
    while lo+1 < hi:
        mid = (lo+hi)//2
        if any_up_to(mid):
            hi = mid
        else:
            lo = mid
    assert t%hi == 0
    return 1+t//hi


def certify(p, q):
    """An independent order-q proof at the small test scale."""
    h = (p-1)//q
    assert p == 1+q*h and p < q**3 and discriminant_allows_prime(h, q)
    for b in range(2, p):
        r = pow(b, h, p)
        if gcd(r-1, p) == 1 and pow(r, q, p) == 1:
            return b
    raise AssertionError(p)


def exact_trials():
    x = 128
    hist = Counter()
    count = queries = 0
    elapsed = direct = 0
    for q in (11, 13, 17, 19, 23, 29, 31, 37):
        assert fmpz(q).is_prime()
        for e in (12, 18, 24, 30, 36):
            t = q*e
            if t > 1024:
                continue
            assert e < x <= t < q**3 and e%q and (t//x)**2*2 < x
            start = process_time()
            tails = tail_values(t, x)
            asked = []

            def read(r):
                asked.append(r)
                return tails[r]

            hit = locate(t, x, read)
            elapsed += process_time()-start
            queries += len(asked)
            start = process_time()
            primes = [d+1 for d in divisors(t) if d >= x and fmpz(d+1).is_prime()]
            direct += process_time()-start
            hist[len(primes)] += 1
            assert hit == max(primes, default=None)
            if hit:
                certify(hit, q)
            for r, value in tails.items():
                active = [p for p in primes if p-1 >= r]
                assert (value+sum(Fraction(1,p) for p in active)).denominator == 1
                assert read_position(t, x, value) == sum(t//(p-1) for p in active)
                count += 1
    print("Exact tail count, search reads, hit counts", count, queries, sorted(hist.items()))
    print("Hasse preparation and lookup vs direct complete checks in seconds", elapsed, direct)


def grid_trials():
    """A decoder check with reciprocal inputs supplied by the HTML, not a timing."""
    labels = visible(SEED)
    x = 1 << 20
    candidates = [p for p in labels if p-1 >= x]
    assert 2*(SEED//x)**2 < x

    def tail(r):
        return -sum((Fraction(1,p) for p in candidates if p-1 >= r), Fraction())

    for d in range(1, SEED//x+1):
        cutoff = (SEED+d-1)//d
        expected = sum(SEED//(p-1) for p in candidates if p-1 >= cutoff)
        assert read_position(SEED, x, tail(cutoff)) == expected
    found = locate(SEED, x, tail)
    total = read_position(SEED, x, tail(x))
    assert (len(candidates), total, found) == (33, 3864, SEED+1)
    print("Grid prefixes, primes, total and first", SEED//x, len(candidates), total, found)


def step_minor(indices, p, t, size):
    reduced = {}
    for i in range(p-1-2*(size-1), p+2*(size-1), 2):
        weight = sum((Fraction(comb(j,i),j+1) for j in indices if j >= i), Fraction())
        # A legal termwise change by an integer divided by the individual power.
        w = p*(weight+Fraction(3*i-5, i**t))
        reduced[i] = w.numerator*pow(w.denominator,-1,p)%p
        assert reduced[i] == int(i < p)
    matrix = [[reduced[p-1+2*(i+j-size+1)] for j in range(size)] for i in range(size)]
    assert nmod_mat(matrix,p).rank() == size


def rank_trials():
    """Check the step obstruction on full tails, pruned tails and power matrices."""
    for t, p in ((60, 43), (132, 83), (180, 127), (276, 197), (396, 283)):
        assert 3*t < 5*p < 4*t and fmpz(p).is_prime()
        step_minor(range(t//3, t+1), p, t, t//10)
    for t, p in ((204, 103), (390, 131), (552, 139), (684, 229), (828, 139)):
        indices = [j for j in divisors(t) if j >= 96]
        assert p-1 in indices and (t//(p-1))**2 < p-1 and fmpz(p).is_prime()
        step_minor(indices, p, t, (p-1)//2)
    for p in (11, 23, 43, 83, 131):
        t = 3*(p-1)
        matrix = [[pow(i+j,t,p) for j in range(p)] for i in range(p)]
        assert nmod_mat(matrix,p).rank() == p
    print("Five full and five pruned step minors, five full-rank power matrices checked")


def target():
    # T < X*512*WHEEL, X=2^N. Use the same window size for every allowed T.
    assert (512*WHEEL).bit_length() == 105
    assert 105+N < 3*STEP_BITS and 105 < STEP_BITS and N > 211
    assert WHEEL > 1 << 95
    assert (1 << 105)*(1 << 107) < 1 << 213
    ell = (N+105-STEP_BITS+1)//2
    assert ell == 110_730_582
    # All prefix locations together, using the fixed prime bases 2 and 3.
    shift = 3*ell+8+1+452+105+520-N
    assert shift == 22 and (BATCHES << shift) < N
    print("Target scale exponent, sufficient output bits, maximum prefix reads", N+107,213,106)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    target()
    exact_trials()
    grid_trials()
    rank_trials()
