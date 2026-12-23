"""One nominee from up to three marked ranks with two affine intervals."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations, combinations_with_replacement
from math import comb, prod
from random import Random

from gfn_theta_line_circle_joint import FORMS, norm_count, split
from gfn_theta_line_lift_price import BITS, DAY, PANEL, TARIFF, YEAR
from gfn_theta_line_linear import EXECUTION, FLOOR, rate
from structure import primes_through


def plan(n, modulus, reply):
    """Return the affine interval and decoding parameters in oriented ranks."""
    hi = n-1
    singleton = (reply-n) % modulus
    pair = (reply-2*n) % modulus
    triple = (reply-3*n) % modulus
    has_pair = pair <= 2*hi
    has_triple = triple <= 3*hi
    if has_pair:
        flip = pair > hi
    else:
        flip = has_triple and singleton < n and 3*singleton > triple
    if flip:
        pair = 2*hi-pair
        triple = 3*hi-triple
    if has_triple:
        left = pair//2+1 if has_pair else max(0, triple-2*hi)
        if singleton < n and not has_pair:
            left = min(left, hi-singleton if flip else singleton)
        right = triple//3
        shift = n+right-triple
    elif has_pair:
        left, right, shift = pair//2+1, pair, 0
    else:
        left = right = singleton if singleton < n else 0
        shift = 0
    return flip, left, right, shift


def nominate(n, marks, modulus=None, shrink=False):
    """All mark-dependent operations other than the two sums use their replies."""
    if modulus is None:
        modulus = 1 << (3*n-1).bit_length()
    second = 1 << ((n-1).bit_length()-int(shrink))
    reply = sum(n+i for i in marks) % modulus
    flip, left, right, shift = plan(n, modulus, reply)
    oriented = [n-1-i if flip else i for i in marks]
    word = sum(x+shift for x in oriented if left <= x <= right) % second
    code = (word-shift) % second
    rank = code if code <= right else n+right-code
    return (n-1-rank if flip else rank), reply, right-left+1


def digits(n, bits):
    base = ((1 << bits)-1)//3+1
    length = 1
    top = n-1
    while 9*top+3 >= 1 << bits:
        top //= base
        length += 1
    return length, base, 2*top+1


def unpacked(n, bits, marks):
    """Compute a rank sum and count as weighted sums modulo 2^bits."""
    length, base, tag = digits(n, bits)
    words = [0]*length
    for x in marks:
        for j in range(length-1):
            x, rem = divmod(x, base)
            words[j] += rem
        words[-1] += tag+x
    assert all(0 <= w < 1 << bits for w in words)
    count = min(3, words[-1]//tag)
    words[-1] -= count*tag
    return count, sum(w*base**j for j, w in enumerate(words))


def raw_choice(n, bits, marks):
    count, total = unpacked(n, bits, marks)
    if count <= 1:
        return total
    cut = total//count
    left, subtotal = unpacked(n, bits, [x for x in marks if x <= cut])
    return subtotal if left == 1 else total-subtotal


def stencil(size, start, step):
    # Check the finite numerator after multiplying by (1-z)^2.
    coefficients = Counter()
    for i in range(size):
        value = start-step*i
        coefficients[i] += value
        coefficients[i+1] -= 2*value
        coefficients[i+2] += value
    exact = Counter({0: start, 1: -(start+step)})
    exact[size] += -start+size*step
    exact[size+1] += start-step*(size-1)
    assert coefficients == exact


def controls():
    for n in (2, 3, 5, 12, 19, 28, 37):
        modulus = 1 << (3*n-1).bit_length()
        for reply in range(modulus):
            flip, lo, hi, offset = plan(n, modulus, reply)
            if lo <= hi:
                stencil(hi-lo+1, (lo if flip else hi)+offset, -1 if flip else 1)
        stencil(n, 2*n-1, 1)
    for sizes in (range(2, 21), (28, 37)):
        hits = zero = lower = shorter = failed_four = 0
        for n in sizes:
            modulus = 1 << (3*n-1).bit_length()
            for count in (1, 2, 3):
                for marks in combinations(range(n), count):
                    answer, first, width = nominate(n, marks)
                    assert answer in marks and 0 <= width <= n, (n, marks, answer, first, width)
                    assert raw_choice(n, 5, marks) in marks
                    zero += first == 0
                    hits += 1
                    lower += nominate(n, marks, modulus//2)[0] not in marks
                    shorter += nominate(n, marks, shrink=True)[0] not in marks
            if n <= 12:
                failed_four += sum(nominate(n, a)[0] not in a for a in combinations(range(n), 4))
        print("Supports, zero replies, short first / second misses, four misses",
              hits, zero, lower, shorter, failed_four)
        assert min(zero, lower, shorter) > 0
        if len(sizes) > 2:
            assert failed_four > 0


def addresses():
    rng = Random(7390834)
    for n in (PANEL, 1 << 23):
        modulus = 1 << (3*n-1).bit_length()
        second = 1 << (n-1).bit_length()
        assert 3*n <= modulus <= 4*n
        worst = (0, 1) if n == PANEL else (0,)
        limit = (modulus-n+2)//3 if n == PANEL else 2*n//3+1
        assert nominate(n, worst)[2] == limit
        gap = modulus-3*n
        ends = sorted({0, 1, 2, n//3, n//2, 2*n//3, n-3, n-2, n-1, gap % n})
        samples = [marks for t in (1, 2, 3) for marks in combinations(ends, t)]
        samples.extend(rng.sample(range(n), 1+i % 3) for i in range(512))
        for marks in samples:
            answer, reply, width = nominate(n, marks)
            assert answer in marks and width <= limit
            for bits in (8, 10, 14):
                assert raw_choice(n, bits, marks) in marks
        print("Ranks, first bits, second bits, supports, width, digit lengths",
              n, modulus.bit_length()-1, second.bit_length()-1, len(samples), limit,
              [digits(n, b)[0] for b in (8, 10, 14)])


def project(value, fields, degree, bits):
    modulus = 1 << bits
    result = value
    for j in range(1, degree):
        root = 1 << (j*fields)
        result = result*(value-root)*pow(1-root, -1, modulus) % modulus
    return result % modulus


def multiplicities():
    primes = primes_through(300_000)
    fresh = [p for p in primes if p > 100_000 and all(split(p, d) for d in FORMS)]
    special = [2753*6689, 2753*3**2, 2753**2]
    outputs = []
    for label in special+fresh:
        value = prod(norm_count(label, disc) for disc in FORMS)
        outputs.append(project(value, 8, 2, 24))
    assert outputs[:3] == [0, 0, 1] and fresh and all(outputs[3:])
    for fields, degree, bits in ((1, 7, 25), (8, 2, 24), (8, 3, 25),
                                  (10, 2, 25), (14, 2, 25)):
        assert project(0, fields, degree, bits) == 0
        for j in range(16):
            assert project(1 << (j*fields), fields, degree, bits) == (j == 0)
    assert project(1 << 16, 8, 2, 25) == 1 << 24
    print("Fresh split primes, planted outputs", len(fresh), outputs[:3])


def splitting():
    rows = 0
    for entries in combinations_with_replacement(range(5), 6):
        if 5*sum(entries) > 24:
            continue
        mass = [1]+[0]*6
        for p in entries:
            mass = [(4-p)*v + (p*mass[i-1] if i else 0) for i, v in enumerate(mass)]
        assert mass[2] >= mass[3] and sum(mass) == 4**6
        for p in range(1, 5):
            original = 16*sum(mass[1:4])+4*p*(mass[0]-mass[3])
            split = (8-p)**2*sum(mass[1:4])+2*p*(8-p)*sum(mass[:3])+p*p*sum(mass[:2])
            assert 4*original-split == p*p*(mass[0]+mass[2]-mass[3]) >= 0
        rows += 1
    cases = 0
    for size in range(2, 13):
        for count in range(2, size+1):
            histogram = Counter()
            for marks in combinations(range(size), count):
                for rank in marks:
                    histogram[sum(marks), rank] += 1
            best = sum(max(histogram[s, i] for i in range(size))
                       for s in range(count*(size-1)+1))
            assert best*(size-count+1) <= count**2*comb(size, count)
            cases += 1
    print("Probability rows, split tests, single-sum cases", rows, 4*rows, cases)


def prices():
    proof = 2*TARIFF*(2*BITS-112_000_000)
    budget = YEAR-75*DAY-2*proof
    print("Remaining, equal calls", budget, budget/2)
    for n, b in ((PANEL, 26), (1 << 23, 25)):
        debit = EXECUTION+D("1.2")**2/(2**b-1)+D(2)**-128
        width = ((1 << 24)-n+2)//3 if n == PANEL else 2*n//3+1
        pmax = D("1.2")/n
        ceiling = (pmax-1).exp()+D("10.8")*pmax+D("1.2")**2/(2**b-1)
        print("Per visit, one affine ceiling", budget/(n+width), ceiling)
        assert ceiling < D(".367883")
        for rho in (D(1), D(".99")):
            t = n*rate(b, rho)
            assert t <= D("1.2") and (-D("1.2")).exp() > D("1.2")**3/6
            floor = 1-(-t).exp()-t**4/24-debit
            assert floor > FLOOR
            if b == 25:
                assert floor-D(".1") > FLOOR
            poisson = (-t).exp()*(t+t*t/2+t**3/6)-debit
            assert poisson >= floor
            print("Slots, density, mean, factorial and Poisson floors", n, rho, round(t, 12),
                  round(floor, 12), round(poisson, 12))
            if b == 25:
                print("Twelve and fourteen field scores", round(poisson-D(".088118"), 12),
                      round(poisson-D(".044546"), 12))


if __name__ == "__main__":
    controls()
    addresses()
    multiplicities()
    splitting()
    with localcontext() as context:
        context.prec = 45
        prices()
