"""Arithmetic pruning of the two highest levels at the first eligible label."""

from functools import cache
from itertools import combinations
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_scalar import check_zero, division_polys, square
from proth_eta import EXPONENT
from proth_eta_inverse import small_primes
from proth_eta_split import leading_weights


LIMIT = 14
BOUND = 302_261
CONTROLS = (27, 93, 1175, 1191)
THREE = ((0, 0), (1, 1), (3, 3))
SIX = (*THREE, (4, 2), (5, 3), (7, 7))


def xor(columns):
    result = set()
    for col in columns:
        result ^= col
    return result


def upper_paths():
    """Descend two levels from Z=32D at R=16, using the scalar Lucas test."""
    paths = []
    n = 32*16//4
    for top in range(4):
        if top & (2*(n-top-1)):
            continue
        column = 2*(n-top)
        for bottom in range(LIMIT-4*top+1):
            if not bottom & (2*(column-bottom-1)):
                paths.append((4*top+bottom, 2*top+bottom))
    expected = {(a, s) for s in range(LIMIT+1) for a in leading_weights(s) if a <= LIMIT}
    assert len(paths) == len(expected) == 11 and set(paths) == expected
    return sorted(paths)


def responses(labels, limit=LIMIT):
    """Expand one multiplier per label over Laurent polynomials in y."""
    def product(left, right):
        out = set()
        for i, j in left:
            for k, v in right:
                if i+k <= limit:
                    out.symmetric_difference_update(((i+k, j+v),))
        return out

    one = {(0, 0)}

    def inverse(tail):
        acc = one
        while tail:
            acc = product(acc, one | tail)
            tail = {(2*i, 2*j) for i, j in tail if 2*i <= limit}
        return acc

    y_pair = {(0, -1), (0, 1)}
    tail = {(i, j) for j in range(1, limit//2+1, 2) for i in range(2*j, limit+1, 2*j)}
    tail |= {(i, -j) for i, j in tail}
    theta = {(i*i, i) for i in range(-isqrt(limit), isqrt(limit)+1)}
    delta = {(i*i, 0) for i in range(1, isqrt(limit)+1, 2)}
    first = inverse(theta-one)
    reciprocal = product(y_pair, inverse(product(y_pair, tail)))
    @cache
    def column(a, s):
        if s:
            return product(column(a, s-1), reciprocal)
        if a:
            return product(column(a-1, 0), delta)
        return first

    rows = {label: column(*label) for label in labels}
    column.cache_clear()
    assert xor(rows.values()) == one
    return rows


def mod_argument(m, location, modulus, depth_loss):
    i, v = location
    r = pow(2, (m-3)//2-depth_loss, modulus)
    return (1+8*r*((29*4**depth_loss-2*i)*r-v)) % modulus


def zero_witnesses(m, auxiliary, depth_loss=0, primes=None):
    """Certify first-power divisibility and a nonsquare cofactor by small residues."""
    unknown = set(auxiliary)
    factors = {}
    height = 29*4**depth_loss
    for p in primes or small_primes(BOUND):
        if p == 2:
            continue
        r = pow(2, (m-3)//2-depth_loss, p)
        for i, v in list(unknown):
            if (1+8*r*((height-2*i)*r-v)) % p:
                continue
            site = (i, v)
            if not mod_argument(m, site, p*p, depth_loss):
                continue
            for l in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
                residue = p*mod_argument(m, site, l, depth_loss)
                if pow(residue, (l-1)//2, l) == l-1:
                    unknown.remove(site)
                    factors[site] = p
                    break
    return factors


def checked(m, sites, factors):
    """Independent factor verification, using 2^m directly in place of R squared."""
    for i, v in sorted(sites):
        def remainder(modulus):
            value = 1 + (29-2*i)*pow(2, m, modulus)
            return (value-8*v*pow(2, (m-3)//2, modulus)) % modulus
        check_zero(remainder, factors[i, v])
    print("m, divisors in offset order", m, [factors[site] for site in sorted(sites)])


def minimum(rows, forced):
    """Enumerate all masks with the leading term and find every minimum support."""
    labels = sorted(rows)
    assert labels[0] == (0, 0)
    admissible = []
    for size in range(len(labels)):
        for subset in combinations(labels[1:], size):
            choice = ((0, 0), *subset)
            if not xor(rows[label] for label in choice) & forced:
                admissible.append(choice)
        if admissible:
            return admissible
    raise AssertionError("Full expansion should cancel all auxiliary rows")


def integer_argument(m, site):
    i, v = site
    return 1+((29-2*i) << m)-(8*v << ((m-3)//2))


def bit(n):
    """Raw two-square parity of a nonsquare 1 mod 8 by factorization."""
    assert n % 8 == 1 and isqrt(n)**2 != n
    return (prod(e+1 for p, e in fmpz(n).factor())//2) % 2


def direct(rows):
    """Literal polynomial division at k=4, independent of the theta transformations."""
    k = 4
    m = 2*k+3
    r = 1 << k
    target = 29*r*r
    z = 32*r*r
    u, v = division_polys(k)
    f = u.copy()
    for i, a in enumerate(v):
        f[i] ^= a
    shifts = [(i, j) for i, a in enumerate(f) if i for j in monomials(a)]
    history = [0]*r
    needed = {z-2*r*s for a, s in rows}
    columns = {}
    s_series = sum(1 << (1 << i) for i in range(1, target.bit_length(), 2))
    mask = (1 << (target+1))-1
    for n in range(z+1):
        value = 0 if n % 2 or n//2 >= len(v) else square(v[n//2])
        for i, j in shifts:
            if i > n:
                break
            value ^= history[(n-i) % r] << j
        history[n % r] = value & mask
        if n in needed:
            columns[n] = multiply(history[n % r], s_series, target+1)
    total = 0
    for (a, s), response in rows.items():
        t_shift = 2*r*r*a-r*s
        # Under q substitution, degree 29 comes from t degrees 5, 21 and 29.
        observed = sum((columns[z-2*r*s] >> (h*r*r-t_shift)) & 1
                       for h in (5, 21, 29) if h*r*r >= t_shift) % 2
        expected = sum(bit(integer_argument(m, site)) for site in response) % 2
        assert observed == expected
        total ^= observed
    assert total == bit(1+(29 << m))
    print("Direct lower columns, recovered bit", len(rows), total)


def descend(labels):
    """Lower by one level, cancelling identical choices over characteristic two."""
    paths = []
    for a, s in labels:
        n = 32*64-2*s
        for r in range(59-4*a):
            if not r & (2*(n-r-1)):
                paths.append((4*a+r, 2*s+r))
    return xor([{p} for p in paths]), len(paths)


def dependencies(columns):
    """A binary kernel basis with masks indexing the original columns."""
    span = {}
    null = []
    for i, column in enumerate(columns):
        combo = 1 << i
        while column:
            pivot = column.bit_length()
            if pivot not in span:
                span[pivot] = column, combo
                break
            vector, mask = span[pivot]
            column ^= vector
            combo ^= mask
        if not column:
            null.append(combo)
    return null


def deeper(upper, inherited):
    """Compare one further expansion of the target correction to all available paths."""
    paths, count = descend(upper)
    assert count == 104 and len(paths) == 96
    labels = sorted(paths)
    reduced, count = descend(THREE)
    assert count == len(reduced) == 29
    rows = responses(labels, 58)
    extras = xor(rows[p] for p in reduced)-{(0, 0)}
    assert extras == {(4*i, 2*v) for i, v in inherited}

    auxiliary = set().union(*rows.values())-{(0, 0)}
    positive = {loc for loc in auxiliary if loc[0] < 58 or loc[1] < 0}
    small = set(small_primes(8191)) | set(inherited.values())
    factors = zero_witnesses(EXPONENT, positive, depth_loss=1, primes=sorted(small))
    forced = sorted(positive-set(factors))
    columns = [sum(1 << i for i, loc in enumerate(forced) if loc in rows[p])
               for p in labels]
    kernel = dependencies(columns)
    assert len(kernel) < 16
    winner = sum(1 << i for i, p in enumerate(labels) if p in reduced)
    sizes = []
    mask = 0
    for index in range(1, 1 << len(kernel)):
        mask ^= kernel[(index & -index).bit_length()-1]
        if mask & 1:
            sizes.append(mask.bit_count())
    assert winner & 1 and min(sizes) == winner.bit_count() == 29 and sizes.count(29) == 1
    assert not xor(rows[p] for p in reduced) & set(forced)
    print("Three levels, forced positions, nullity, best support, ties",
          len(forced), len(kernel), min(sizes), sizes.count(29))


def run():
    rows = responses(upper_paths())
    target = {(0, 0)}
    auxiliary = set().union(*rows.values())-target
    assert len(auxiliary) == 106
    print("Upper paths, merged auxiliary locations", len(rows), len(auxiliary))
    direct(rows)

    three = xor(rows[label] for label in THREE)-target
    six = xor(rows[label] for label in SIX)-target
    assert len(three) == 18 and len(six) == 8
    print("Three-term offsets", sorted(three))
    print("Six-term offsets", sorted(six))
    forced = set()
    for m in (EXPONENT, *CONTROLS):
        factors = zero_witnesses(m, auxiliary)
        missing = auxiliary-set(factors)
        forced |= missing
        checked(m, six, factors)
        print("Unresolved witness locations and cumulative union", len(missing), len(forced))
        if m == EXPONENT:
            checked(m, three, factors)
            deeper(rows, {site: factors[site] for site in three})
            solutions = minimum(rows, forced)
            assert THREE in solutions
            print("Minimum prize-only corrections including constant", solutions)
        else:
            n = 1+(29 << m)
            assert (pow(3, (n-1)//2, n) == n-1) == (m != 1191)
            if m == 1191:
                check_zero(lambda modulus: n % modulus, 82_889)
            if m == 27:
                extra = [integer_argument(m, site) for site in three
                         if bit(integer_argument(m, site))]
                assert extra == [1_744_699_393] and fmpz(extra[0]).is_prime()
                print("Lost prime at m=27 due to shifted prime", n, extra)
    solutions = minimum(rows, forced)
    assert SIX in solutions
    print("Minimum common corrections including constant", solutions)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    run()
    print("Total CPU seconds", round(process_time()-start, 4))

