"""Read flat prime rows as parities of positive quadratic-form coefficients."""
from collections import Counter, defaultdict
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_reciprocal_binary import encode
from grid_reciprocal_flat import (
    COUNT, HEIGHT, MIN_W, N, ROWS, SMALL_Y, T, TRIALS, UPPER, wheel_bounds,
)
from grid_strip_holdout import small_primes


SMOOTH = 65_536


def class_number(p):
    """Reduced positive forms of fundamental discriminant -p, p = 3 mod 4."""
    count = 0
    for a in range(1, isqrt(p//3)+1):
        for b in range(1-a, a+1):
            c, remainder = divmod(b*b+p, 4*a)
            if not remainder and (a < c or (a == c and b >= 0)):
                count += 1
    return count


def levels():
    """Return (K,p,h) in priority order. The six-unit case goes last."""
    table = []
    for p in small_primes(947):
        if p % 4 != 3:
            continue
        h = class_number(p)
        if h == 1:
            table.append((1, p, h))
        elif h in (3, 5, 7):
            for ell in (2, 3, 5, 7):
                scale = ell**(h-1)
                if 4*ell < p and scale <= 81 and pow(ell, (p-1)//2, p) == 1:
                    table.append((scale, p, h))
                    break
    assert len(table) == len({p for _, p, _ in table}) == 36
    assert Counter(h for _, _, h in table) == {1: 7, 3: 13, 5: 11, 7: 5}
    return sorted(table, key=lambda row: (row[1] == 3, row[0], row[1]))


def character(p):
    values = [pow(i, (p-1)//2, p) for i in range(p)]
    return [-1 if x == p-1 else x for x in values]


def check_products(table):
    """Compare direct square products with independent ideal and divisor counts."""
    end = 1024
    tau = [0]*(end+1)
    for j in range(1, end+1):
        for n in range(j, end+1, j):
            tau[n] += 1
    checked = nonsquare = 0
    for scale, p, _ in table:
        chi = character(p)
        ideals = [0]*(end+1)
        for j in range(1, end+1):
            for n in range(j, end+1, j):
                ideals[n] += chi[j % p]

        counts = [0]*(end+1)
        maximum = 4*scale*end
        for y in range(1, isqrt(maximum//p)+1):
            shift = p*y*y
            for x in range(1, isqrt(maximum-shift)+1):
                n, remainder = divmod(x*x+shift, 4*scale)
                if not remainder:
                    counts[n] += 1
        for n in range(1, end+1, 2):
            if gcd(n, p*scale) != 1:
                continue
            square = isqrt(n)**2 == n
            assert 2*counts[n]+square == (3 if p == 3 else 1)*ideals[n]
            checked += 1
            if not square and chi[n % p] == 1:
                assert counts[n] % 2 == (tau[n]//2) % 2
                nonsquare += 1
    print("Levels, coefficient checks, split nonsquare checks", len(table), checked, nonsquare)


def buckets(step, width):
    """Group the shared first theta series by residue and quotient."""
    table = defaultdict(list)
    for x in range(1, isqrt(step*(width+1)-1)+1):
        quotient, residue = divmod(x*x, step)
        table[residue].append(quotient)
    return table


def read_row(start, step, p, width, table, weights):
    """XOR the two field labels of each matching pair, including cancellations."""
    first = third = pairs = 0
    for y in range(1, isqrt((start+step*width-1)//p)+1):
        carry, residue = divmod(start-p*y*y, step)
        for quotient in table.get(residue, ()):
            d = quotient-carry
            if 1 <= d <= width:
                first ^= weights[d][0]
                third ^= weights[d][1]
                pairs += 1
    return (first, third), pairs


def flat_control(catalogue):
    """Use all the admissible shifts in the reduced flat grid."""
    q, wheel, width = 29*31, 2310, 4
    stride = q*wheel
    available = [(scale, p) for scale, p, _ in catalogue if wheel % p == 0]
    assert available == [(1, 7), (1, 11), (1, 3)]
    weights = [None]+[encode([d]) for d in range(1, width+1)]
    rows = Counter()
    shifts = []
    for c in range(wheel):
        a = 1+q*c
        if gcd(a, wheel) != 1:
            continue
        for scale, p in available:
            if pow(a, (p-1)//2, p) == 1:
                shifts.append((a, scale, p))
                rows[p] += 1
                break
        else:
            rows[None] += 1
    assert rows == {7: 240, 11: 120, 3: 60, None: 60}

    started = process_time()
    tables = {k: buckets(4*k*stride, width) for k in {s[1] for s in shifts}}
    reads = [read_row(4*k*a, 4*k*stride, p, width, tables[k], weights) for a, k, p in shifts]
    elapsed = process_time()-started
    started = process_time()
    truth = [[bool(fmpz(a+stride*d).is_prime()) for d in range(1, width+1)]
             for a, _, _ in shifts]
    direct = process_time()-started
    extra = count = squares = 0
    for (a, _, p), (word, pairs), row in zip(shifts, reads, truth, strict=True):
        marks = []
        reference = 0
        chi = character(p)
        for d, prime in enumerate(row, 1):
            n = a+stride*d
            root = isqrt(n)
            square = root**2 == n
            character_sum = 2*sum(chi[j % p] for j in range(1, root+1) if n % j == 0)
            if square:
                character_sum -= chi[root % p]
            representations = ((3 if p == 3 else 1)*character_sum-square)//2
            if representations % 2:
                marks.append(d)
                extra += not prime
            assert not prime or d in marks
            squares += square
            reference += representations
        assert word == encode(marks) and reference == pairs
        count += pairs
    assert (sum(map(sum, truth)), extra, squares, count) == (540, 19, 0, 2041)
    print("Rows by level and skipped", dict(rows))
    print("Positions, primes, extra marks, squares, pairs", len(shifts)*width,
          sum(map(sum, truth)), extra, squares, count)
    print("Shared square read and direct prime checks in CPU ms", elapsed*1000, direct*1000)


def local_checks(table):
    """Count norm residues directly at ramified primes and at every scale prime."""
    checked = 0
    for scale, p, _ in table:
        chi = character(p)
        for ell in sorted({2, 3, 5, 7, p}):
            power = 1
            e = 0
            while scale % (power*ell) == 0:
                power *= ell
                e += 1
            modulus = power*ell
            a, b = np.ogrid[:modulus, :modulus]
            norm = a*a + a*b + ((p+1)//4)*b*b
            units = (norm[norm % power == 0]//power) % ell
            counts = np.bincount(units, minlength=ell)[1:]
            expected = (e+1)*power*(ell-1)*(ell-chi[ell % p])
            assert counts.sum() == expected
            if ell == p:
                assert np.array_equal(counts, [p*(1+symbol) for symbol in chi[1:]])
            else:
                assert np.all(counts == counts[0])
            checked += 1
    print("Local norm counts and unit distributions", checked)


def pair_bound(table):
    """Bound the expected number of actual matching pairs over all raw tickets."""
    two = arb(2)
    primes = list(small_primes(SMOOTH))
    primorial = prod(primes, start=fmpz(1))
    unit_fraction = arb(prod((ell-1 for ell in primes), start=fmpz(1)))/primorial
    assert SMOOTH < SMALL_Y and primorial.bit_length() == 94_027
    assert 4*max(k for k, _, _ in table) < 2**9 and 1+max(p for _, p, _ in table) < 2**10
    margin = N//2-UPPER-primorial.bit_length()-9-5
    assert margin > 54_000_000
    assert two**-492 + 4*two**-margin < two**-490
    total = arb(0)
    for i, (_, p, h) in enumerate(table):
        chi = character(p)
        local = prod((ell-chi[ell % p] for ell in primes), start=fmpz(1))
        total += h*(arb(local)/primorial)/(arb(p).sqrt()*2**i)
    bound = TRIALS*arb.pi()*(T+1)*unit_fraction*(1+two**-490)*total/2
    assert bound < 12_650_922
    print("Expected positive pair count upper over the full cap", bound)


def loss(table):
    two = arb(2)
    lower, _ = wheel_bounds()
    assert (TRIALS, T, ROWS, COUNT) == (50_000, 5000, 1098, 5_490_000)
    assert MIN_W == 221_243_946 and HEIGHT % 2 == 0 and HEIGHT == N+44
    missed = TRIALS*two**(-len(table))/lower
    small = TRIALS*T*2*(1+two**-492)/(SMALL_Y*(MIN_W-200)*two.log())
    tail = TRIALS*T*(two**-100 + two**(HEIGHT//2-MIN_W))
    assert missed < arb("2.168e-8") and small < arb("2.127e-8") and tail < two**-72
    success = arb("0.5000341992")-missed-small-tail
    assert success > arb("0.50003415626")
    print("Uncovered, short and long square tails, success lower", missed, small, tail, success)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 180
    table = levels()
    check_products(table)
    flat_control(table)
    local_checks(table)
    pair_bound(table)
    loss(table)
