"""Finite odd-parameter sieve, sparse gcd reductions and ideal separation controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, exp, gcd, log, log1p, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_start import B, K_BITS, data, modular_powers, prime_segments
from structure import primes_through


J = 256
RAW = 2**(J-4)
SCALE = 2**50
ORDER = 11


def primitive_gcds(k, j, sign, m):
    """Compute both gcds without constructing K, A, D, b, c or d."""
    scale = 1 << j
    u = scale+m
    linear = 2*scale**2-u*u
    constant = 2*(scale*(1+sign)+sign*m)
    first = abs(linear**2-2*scale**2*constant**2)
    second = abs(2*(scale*sign+u)**2-u**2)
    assert 0 < first < 2**(4*j+6) and 0 < second < 2**(2*j+4)
    x = pow(2, k-j, first)
    common = gcd(first, 2*(scale*x)**2-1, linear*x+constant)
    y = pow(2, k-j, second)
    return common, gcd(second, sign-u*y)


def accumulate(totals, primes, roots):
    """Each entry is a lower approximation in units of 1/SCALE."""
    powers = np.full_like(primes, SCALE)
    for i in range(len(totals)):
        powers = powers*roots//primes
        totals[i] += int(powers.sum())


def bonferroni(totals, count):
    """Enclose the elementary symmetric sums by interval Newton identities."""
    powers = [(Q(x, SCALE), Q(x+2*count, SCALE)) for x in totals]
    terms = [(Q(1), Q(1))]
    lower = Q(1)
    for j in range(1, len(totals)+1):
        left = right = Q()
        for i in range(1, j+1):
            a, b = terms[j-i]
            x, y = powers[i-1]
            if i % 2:
                left += a*x
                right += b*y
            else:
                left -= b*y
                right -= a*x
        low, high = max(Q(), left/j), right/j
        assert 0 <= low <= high
        terms.append((low, high))
        if j % 2:
            lower -= high
        else:
            lower += low
    # Use upper endpoints on positive terms and lower on negative terms.
    upper = sum(b if i % 2 == 0 else -a for i, (a, b) in enumerate(terms[:-1]))
    return lower, upper


def errors(classes, order):
    return sum(comb(classes, j) for j in range(order+1))


def crude_block_cap(width):
    fractions = [Q(1, 7)]+[Q(4, p) for p in primes_through(256) if p % 16 in (1, 15)]
    main = sum((-1)**j*sum(prod(group) for group in combinations(fractions, j))
               for j in range(5))
    return main+Q(errors(1+4*(len(fractions)-1), 4), width)


def prefix_control():
    """Count the actual roots through 256 directly, without the splitting formula."""
    primes, counts = [], []
    for p in primes_through(256)[1:]:
        a, _, r = data(pow(2, K_BITS, p))
        roots = sum((a*a-2*(r-c*c)**2) % p == 0 for c in range(p))
        if roots:
            primes.append(p)
            counts.append(roots)
    totals = [0]*ORDER
    accumulate(totals, np.array(primes), np.array(counts))
    weights = [Q(n, p) for n, p in zip(counts, primes)]
    for i, x in enumerate(totals, 1):
        exact = sum(w**i for w in weights)*SCALE
        assert x <= exact <= x+2*len(primes)
    low, high = bonferroni(totals, len(primes))
    exact = prod(1-w for w in weights)
    assert low <= exact <= high <= crude_block_cap(B)
    print("Direct prefix active, product", len(primes), float(exact))


def gcd_timing():
    rng = Random(20261218)
    inputs = [(1-2*(i % 2), 2**(J-3)+2*rng.randrange(RAW)+1) for i in range(4096)]
    start = process_time()
    for sign, m in inputs:
        primitive_gcds(K_BITS, J, sign, m)
    elapsed = process_time()-start
    print("Gcd pairs, CPU seconds, microseconds each", len(inputs), elapsed, elapsed*1e6/len(inputs))


def extra_octave():
    """Extra root losses and log gain after applying both primitive gcds."""
    odd = count = total = conditional = 0
    exceptions = []
    for primes in prime_segments(26):
        if primes[-1] < B:
            continue
        assert primes[0] > B
        odd += len(primes)
        primes = primes[(primes % 16 == 1) | (primes % 16 == 15)]
        count += len(primes)
        k = modular_powers(np.full_like(primes, 2), K_BITS, primes)
        a, den, _ = data(k)
        at_a = a % primes == 0
        at_d = den % primes == 0
        exceptions.extend((int(p), 'A') for p in primes[at_a])
        exceptions.extend((int(p), 'D') for p in primes[at_d])
        generic = 4*SCALE//primes
        total += int(generic.sum())
        mass = np.where(at_a, 0, np.where(at_d, 2*SCALE//(primes-1), generic))
        conditional += int(mass.sum())
    extra = Q(total+count, SCALE)
    low = Q(conditional, SCALE)
    high = Q(conditional+count, SCALE)*B/(B-4)
    assert (odd, count, exceptions) == (1_894_120, 473_570, [])
    assert extra < Q(3_921_531_603, 10**11)
    assert Q(3_921_531_560, 10**11) < low <= high < Q(3_921_532_070, 10**11)
    print("Extra odd, fully split, exceptions, raw mass, conditional log gain",
          odd, count, exceptions, float(extra), float(low), float(high))
    return count, extra, low, high


def price(width, accepted, log_low, log_high, blocks=1):
    path = (4*K_BITS-1)*SQUARE_SECONDS+Q(9*J+12, 1000)
    print("Path days", float(path/86400))
    # Use the same unrounded generic center and log margins as quadratic_line_start.py.
    generic = 1.00000033759101
    margin = .000000121
    log_gain = (.09+4*.00003714)*B/(B-4)
    for correction in (-margin+float(log_low), margin+log_gain+float(log_high)):
        rate = 1.34042580e-7*generic*exp(correction)
        tests = ceil(log(.5)/log1p(-rate))
        years = ((tests+1)*path+75*86400+Q(2*B, 1000))/(365*86400)
        extra = (blocks-1)*Q(2*B, 1000)/(365*86400)
        print("Local rate, independent median, chance at floor of guaranteed mean count,",
              "years for one scan and with expected discards",
              rate, tests, -np.expm1(int(accepted*width)*log1p(-rate)), float(years),
              float(years+extra))


def target():
    totals = [0]*ORDER
    merged = []
    odd = active = classes = 0
    for primes in prime_segments(25):
        odd += len(primes)
        k = modular_powers(np.full_like(primes, 2), K_BITS, primes)
        a, den, _ = data(k)
        assert np.all(a % primes)
        full = (primes % 16 == 1) | (primes % 16 == 15)
        double = den % primes == 0
        merged.extend(map(int, primes[double]))
        roots = np.where(double, 1+2*full, 4*full)
        live = roots > 0
        active += int(live.sum())
        classes += int(roots.sum())
        accumulate(totals, primes[live], roots[live])
    assert (odd, active, classes) == (2_063_688, 515_861, 2_063_438)
    assert merged == [7, 7207] and all(p % 16 == 7 for p in merged)
    low, high = bonferroni(totals, active)
    e10, e11 = errors(classes, 10), errors(classes, 11)
    assert e11 < 2**206 and e10 < 2**188
    assert low > Q(13_157_415_318, 10**11) and high < Q(13_158_648_962, 10**11)
    amass = Q(3714, 10**8)
    dmass = Q(58_664_890, 10**9)+Q(166_096_418//25-6_283_258, 2**28)
    omitted = 2*3_610_184+166_096_418//25
    assert omitted < 2**24
    loss = high*(2*amass+dmass)+Q(omitted*(1+e10), RAW)
    accepted = low-Q(e11, RAW)-loss
    assert loss < Q(7_906_046, 10**9)
    assert accepted-Q(5_171_096, RAW) > Q(1236681, 10**7)
    assert accepted*B > 4_149_613
    cap = crude_block_cap(B)
    threshold = Q(1, 100)
    dense = (accepted-threshold)/(cap-threshold)
    strikes = ceil(Q(totals[0]+2*active, SCALE)*B)+classes
    print("Odd primes, active, roots, exceptions", odd, active, classes, merged)
    print("Mass, 11/10 sieve, error bits", totals[0]/SCALE, float(low), float(high),
          e11.bit_length(), e10.bit_length())
    print("Gcd loss, accepted, block mean, proposals", float(loss), float(accepted),
          float(accepted*B), float(1/accepted))
    print("Block cap, dense fraction, strikes", float(cap), float(dense), strikes)
    assert dense > Q(282836, 10**6) and cap < Q(41_188_621, 10**8)
    price(B, accepted, 0, 0)
    count, extra, log_low, log_high = extra_octave()
    extended = accepted-high*extra-Q(4*count*(1+e10), RAW)
    cap = crude_block_cap(2*B)
    threshold = Q(5_171_096, 2*B)
    dense = (extended-threshold)/(cap-threshold)
    strikes = ceil((Q(totals[0]+2*active, SCALE)+extra)*(2*B))+classes+4*count
    print("Extended lower bound, mean, cap, dense fraction, strikes",
          float(extended), float(extended*2*B), float(cap), float(dense), strikes)
    assert extended*2*B > 7_952_930 and dense > Q(1250904, 10**7)
    assert extended-Q(5_171_096, RAW) > Q(1185079, 10**7) and 1/dense < 8
    assert cap < Q(40_843_621, 10**8)
    assert (1-Q(1185079, 10**7))**2048*5_171_096 < Q(1, 2**350)
    assert Q(7, 8)**256 < Q(1, 2**49)
    price(2*B, extended, log_low, log_high, 1/dense)


def toy_roots(k, x, sign, stats):
    a, den, radius = data(k)
    classes = {}
    for p in primes_through(31)[1:]:
        roots = set()
        for c in range(p):
            d = radius-c*c
            n = a*a-2*d*d
            if n % p:
                continue
            m = (sign-k-c)*pow(x, -1, p) % p
            roots.add(m)
            double = c*d % p == 0
            assert double == ((a % p == d % p == 0) or (den % p == c == 0))
            if double:
                assert n % (p*p) == 0
                stats["merged"] += 1
        expected = 4*int(p % 16 in (1, 15))
        if a % p == 0:
            expected //= 2
        elif den % p == 0:
            expected = 1+expected//2
        assert len(roots) == expected
        if roots:
            classes[p] = roots
    return classes


def check_progressions(rows, classes, stats):
    masses = [len(roots) for roots in classes.values()]
    totals = [0]*ORDER
    accumulate(totals, np.array(list(classes)), np.array(masses))
    low, high = bonferroni(totals, len(classes))
    exact = prod(1-Q(len(roots), p) for p, roots in classes.items())
    assert low <= exact <= high
    for step in (1, 37, 41):
        for residue in range(step):
            section = rows[residue::step]
            passed = sum(good for _, good in section)
            assert low*len(section)-errors(sum(masses), 11) <= passed
            assert passed <= high*len(section)+errors(sum(masses), 10)
            stats["progressions"] += 1


def image(k, b, d, p):
    a, _, _ = data(k)
    t = -a*pow(d, -1, p) % p
    u, v = 2*k+1+t*b, b+(t-1)*(k+1)
    theta = -u*pow(v, -1, p) % p
    assert (t*t-2) % p == (theta*theta-2-t) % p == 0
    return t, theta


def check_pairs(k, blocks, stats):
    for block in blocks:
        for (b, d, n), (bb, dd, nn) in combinations(block, 2):
            stats["pairs"] += 1
            assert gcd(n, b-bb) == 1
            common = gcd(n, nn)
            if common > 1:
                stats["shared norms"] += 1
                for p, _ in fmpz(common).factor():
                    assert image(k, b, d, int(p)) != image(k, bb, dd, int(p))
                    stats["shared primes"] += 1


def small():
    stats = Counter()
    extra = Counter()
    wheel = prod(primes_through(31)[1:])
    extended = prod(primes_through(63)[1:])
    full = prod(p for p in primes_through(63) if p > 31 and p % 16 in (1, 15))
    for bits, sign in product((12, 14, 16, 18), (-1, 1)):
        k, j, x = 1 << bits, bits-4, 16
        a, den, radius = data(k)
        classes = toy_roots(k, x, sign, stats)
        rows = []
        blocks = []
        wide = []
        for m in range(2**(j-3)+1, 2**(j-2), 2):
            if len(rows) % 32 == 0:
                blocks.append([])
            if len(rows) % 64 == 0:
                wide.append([])
            b = sign-m*x
            c = b-k
            d = radius-c*c
            n = a*a-2*d*d
            assert 2*k**4 < n < 4*k**4 and (d & -d) == 2*x
            assert ((n-1) & (1-n)) == 8*x*x
            good = all(m % p not in roots for p, roots in classes.items())
            assert good == (gcd(n, wheel) == 1)
            filters = primitive_gcds(bits, j, sign, m)
            assert filters == (gcd(a, d), gcd(den, c))
            is_prime = int(fmpz(n).is_prime())
            rows.append((m, good))
            stats["raw"] += 1
            stats["raw primes"] += is_prime
            if good:
                stats["wheel"] += 1
                if filters == (1, 1):
                    blocks[-1].append((b, d, n))
                    stats["accepted"] += 1
                    stats["prime"] += is_prime
                    assert gcd(n, full) == gcd(n, extended)
                    if gcd(n, full) == 1:
                        wide[-1].append((b, d, n))
                        extra["accepted"] += 1
                        extra["prime"] += is_prime
        check_progressions(rows, classes, stats)
        check_pairs(k, blocks, stats)
        check_pairs(k, wide, extra)
    assert extra["shared norms"] > 0 and stats["shared norms"] > 0
    assert stats["raw primes"] == stats["prime"] == extra["prime"]
    print("Small controls", dict(stats))
    print("Extended controls", dict(extra))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    small()
    prefix_control()
    target()
    gcd_timing()
    print("CPU seconds excluding imports", process_time()-begin)
