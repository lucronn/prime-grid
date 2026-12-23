"""Offline triangular recurrences, clipped theta products and shifted prime budgets."""

from collections import Counter
from decimal import Decimal as D, getcontext
from math import comb, factorial, gcd, isqrt, prod

from flint import fmpz

from prime_norm_window_affine import split_exists
from prime_norm_window_fibres import (
    BOOST, DIGIT_LOSS, EULER, EXPONENT, G, GRH_RATE, LAMBDA, LN2, LOSS,
    PENTAGONALS, PI_UPPER, SMALL, WHEEL, YEAR, coefficients, descend, layer,
)
from prime_norm_window_resolvent import UPPER

getcontext().prec = 58
LIMIT = 16_384
MASK = (1 << LIMIT)-1
WIDTH = 18
N = 2**WIDTH
ELL = WHEEL.bit_length()
R = EXPONENT
A = R-ELL-WIDTH+7
NEW_HEIGHT = 2*R+18
RATE = (1-D(2)**-80)*3/(NEW_HEIGHT*LN2)
PAIR_SLACK = 1+D(2)**-190
PRIME_TAIL = D(2)/1024**2+1/D(3*1024)


def triangle(k):
    return k*(k+1)//2


def bit_indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def multiply(bits, exponents):
    result = 0
    for shift in exponents:
        if shift < LIMIT:
            result ^= bits << shift
    return result & MASK


def geometric(series, length, step):
    return multiply(series, range(0, length*step, step))


def section(series, scale, residue):
    return sum(((series >> offset) & 1) << i
               for i, offset in enumerate(range(residue, LIMIT, scale)))


def recurrences(full, shells):
    stats = Counter()
    triangles = [triangle(k) for k in range(isqrt(2*LIMIT)+1)]
    assert multiply(EULER, [2*i for i in PENTAGONALS]) == sum(1 << t for t in triangles if t < LIMIT)
    e20 = multiply(sum(1 << (4*i) for i in PENTAGONALS if 4*i < LIMIT),
                   [16*i for i in PENTAGONALS])
    partial = [0]
    for i in range(8):
        partial.append(partial[-1] ^ (shells[i] & MASK))
    assert partial[-1] == full & MASK
    for cutoff in (1, 2, 3, 5, 8):
        source = multiply(partial[cutoff], triangles)
        child = sum(1 << (4*i+2) for i in bit_indices(partial[cutoff-1]) if 4*i+2 < LIMIT)
        for step in (4, 16, 64, 100, 192, 256):
            for length in (1, 2, 4, 8):
                lifted = geometric(source, length, step)
                assert lifted == geometric(e20, length, step) ^ geometric(child, length, step)
                compressed = section(lifted, 4, 2)
                expected = geometric(partial[cutoff-1], length, step//4)
                clip = (1 << (LIMIT//4))-1
                assert compressed == expected & clip
                stats["parent bits"] += LIMIT
                for name, series in (
                    ("stride", geometric(partial[cutoff-1], length, step)),
                    ("cutoff", geometric(partial[cutoff], length, step//4)),
                    ("endpoint", geometric(partial[cutoff-1], length-1, step//4)),
                ):
                    stats[name] += ((compressed ^ series) & clip).bit_count()

    # Clear the denominator in the section identity, retaining the exact finite mask.
    for t in range(1, 5):
        residue, scale = layer(t)[0], 4**t
        assert 0 <= residue < scale and (3*residue+2) % scale == 0
        length = len(range(residue, LIMIT, scale))
        clip = (1 << length)-1
        base = section(EULER, scale, 0)
        wrong = section(EULER, scale, residue)
        for count in (1, 2, 4, 8):
            for step in (1, 3, 7):
                top = section(geometric(full ^ partial[t], count, step*scale), scale, residue)
                left = multiply(top, PENTAGONALS)
                below = geometric(full, count, step)
                right = multiply(below, bit_indices(base))
                assert (left ^ right) & clip == 0
                stats["inverse bits"] += length
                stats["wrong residue"] += ((left ^ multiply(below, bit_indices(wrong))) & clip).bit_count()
    assert all(stats.values())
    print("recurrence", dict(stats))


def child_theta(first, stride, limit):
    # Translate to the unique representative closest to -1/2.
    k = (first+stride//2) % stride-stride//2
    origin = triangle(k)
    gap = stride**2
    offset = stride*(stride+2*k+1)//2
    assert 0 < offset < gap
    bits = 1 << origin
    for start in (gap, offset, gap-offset):
        for exponent in range(start, limit+1, gap):
            bits ^= bits << exponent
            bits &= (1 << (limit+1))-1
    return bits


def cancel_classes(top, first, stride, theta, full, stats):
    # Clear just the Euler factors left after removing the triple product.
    k = (first+stride//2) % stride-stride//2
    offset = stride*(stride+2*k+1)//2
    period = stride**2
    clip = (1 << (top+1))-1
    result = multiply(full, bit_indices(theta)) & clip
    for i in range(1, top+1):
        if i % period not in (0, offset, period-offset):
            result ^= (result << i) & clip
    expect = sum(1 << (triangle(k)+3*t*(t+1)) for t in range(isqrt(top//3)+1))
    assert result == expect & clip
    stats["cleared bits"] += top+1
    stats["one extra factor"] += (result << offset & clip).bit_count()


def bilateral(full):
    stats = Counter()
    for q, n in ((4, 4), (8, 8), (12, 4), (20, 8), (40, 4)):
        m = q*(n-1)
        for base in (113, 257, 353, 641, 881, 1121, 1361, 1601):
            assert base % 24 == 17
            top = (base-17)//24+triangle(m)
            outside = triangle(-q*(n+1))
            assert top < LIMIT and outside > top
            assert child_theta(q, 2*q, outside) >> outside == 1
            stats["exterior"] += 1
            positions = {j: triangle(q*(2*j+1)) for j in range(-n//2, n//2)}
            assert len(set(positions.values())) == n and max(positions.values()) <= top
            labels = {j: 24*(top-t)+17 for j, t in positions.items()}
            ordinary = {j: (prod(e+1 for p, e in fmpz(label).factor())//2) & 1
                        for j, label in labels.items()}
            marks = sum(v << (j % n) for j, v in ordinary.items())
            if marks.bit_count() % 2:
                assert marks >> descend(marks, n) & 1
                stats["odd"] += 1
            for depth in range(n.bit_length()):
                step = 2**depth
                for residue in range(step):
                    want = {j: t for j, t in positions.items() if j % step == residue}
                    theta = child_theta(q*(2*residue+1), 2*q*step, top)
                    assert theta == sum(1 << t for t in want.values())
                    if q <= 8 and base == 1601:
                        cancel_classes(top, q*(2*residue+1), 2*q*step, theta, full, stats)
                    expected = sum(ordinary[j] for j in want) % 2
                    assert (multiply(full, bit_indices(theta)) >> top) & 1 == expected
                    stats["children"] += 1
                    for sign in (-1, 1):
                        single = sum(ordinary[j] for j in want if (2*j+1)*sign > 0) % 2
                        stats["one sign"] += single != expected
    print("bilateral", dict(stats))
    assert stats["one sign"] and stats["odd"]


def certificates():
    stats = Counter()
    for r in (12, 13, 16):
        power, q = 2**(r-1), 5*2**(r-4)
        span = 5*2**(r-5)
        for n in (4, 8, 16):
            m = q*(n-1)
            for x in (*range(24), span-1):
                base = 2**(2*r)+power*(3+6*x)+1
                if base % 5 == 0:
                    continue
                top = base+24*triangle(m)
                assert top < 24*triangle(-q*(n+1))
                for j in range(-n//2, n//2):
                    k = q*(2*j+1)
                    label = top-24*triangle(k)
                    assert label >= base and label % 24 == 17 and label % 5 == base % 5
                    assert (label-1) % power == 0 and label < power**3
                    product_ab, sum_ab = divmod((label-1)//power, power)
                    split = split_exists(sum_ab, product_ab)
                    prime = bool(fmpz(label).is_prime())
                    for witness in (3, 6):
                        passes = pow(witness, (label-1)//2, label) == label-1
                        assert (passes and not split) == prime
                    stats["labels"] += 1
                    stats["primes"] += prime
                    stats["extra valuation"] += (label-1) % (2*power) == 0
    print("proofs", dict(stats))


def conics():
    stats = Counter()
    for dilation, gap in ((1, 0), (9, 1), (25, 3), (81, 10), (4, 101706), (2, 519688)):
        constant = 8*gap+1-dilation
        hits = []
        for j in range(64):
            k = 20*(2*j+1)
            target, rem = divmod(triangle(k)-gap, dilation)
            if not rem and target >= 0 and isqrt(8*target+1)**2 == 8*target+1:
                hits.append(j)
        if not constant:
            assert hits == [j for j in range(64) if (40*(2*j+1)+1) % isqrt(dilation) == 0]
            stats["degenerate"] += len(hits)
        else:
            assert len(hits) == 5
            stats["five-hit cases"] += 1
        for p in SMALL[:25]:
            if (20*dilation*constant) % p == 0:
                continue
            residues = {dilation*t*t % p for t in range(p)}
            allowed = {j for j in range(p) if ((40*(2*j+1)+1)**2-constant) % p in residues}
            assert len(allowed) <= (p+3)//2
            assert {j % p for j in hits} <= allowed
            stats["primes"] += 1
            stats["sharp"] += 2*len(allowed) == p+3
    print("conics", dict(stats))


def prime_sieve_constant(log_u, rate):
    log_z = log_u//2-200
    return 18*PAIR_SLACK/(log_z*LN2*rate)**2


def hard_blocks():
    assert R-1800+ELL+257 <= R-126
    assert (R-LAMBDA-3)//2 == 83_048_113
    # Rosser-Schoenfeld, with a debit for primes dividing the conic constant.
    count = D(2)**128/(128*LN2)-D(2)**127*(1+D("1.5")/(127*LN2))/(127*LN2)
    assert count-2**26 > 2**120 and 2**257/(1+D(2)**120/2) < D(2)**138
    assert 67+138 < 220
    # Sieve actual omitted prime representations on the narrow last slot.
    primes = [p for p in range(5, 4097) if fmpz(p).is_prime()]
    losses = [D(2*p-1 if p % 4 == 1 else 1)/(p*p) for p in primes]
    prod_bound = prod(1-x for x in losses)+sum(losses)**15/factorial(15)
    weights = sum(comb(len(primes), j)*2**j for j in range(15))
    assert weights < 2**106
    error = D(weights)*D(2)**(WIDTH+3-171)
    assert PI_UPPER/3*prod_bound+error < D(".201817")
    # Average singular factors on W times 2^(r-1800) times the odd ranks.
    tail = (1+(R+1)*LN2)**3 / D(2)**256
    pairs = prime_sieve_constant(G-ELL-WIDTH, GRH_RATE)*((3*PRIME_TAIL).exp()+tail)
    assert pairs < D("32.033")
    print("omission", len(primes), float(prod_bound), float(error), "pairs", float(pairs))
    mean = BOOST*GRH_RATE
    for cutoff in (25, 26, 27, 28, 29, 30, None):
        width = 17 if cutoff == 25 else 18
        missing = D(".201817")/(2**cutoff*GRH_RATE) if cutoff else D(0)
        threshold = 1/(2**36*mean)
        hard = (1-missing-threshold)**2/(pairs+1/(2**256*mean**2))
        z = 2**width*BOOST*UPPER
        ceiling = z/(z+hard)
        assert ceiling < D(".5")
        print("cutoff, hard lower, stop ceiling", cutoff, float(hard), float(ceiling))


def new_calendar():
    ratio = D(WHEEL)/2**ELL
    assert ratio > D(".957") and 42*ratio**2/16 > 2
    assert 2+12*2**14 < 2**18
    assert A == R-1428 and A+3+WIDTH-1 < R-LAMBDA
    assert NEW_HEIGHT-2*(A+3) == 2868 and 2868 < A+3
    assert (D(2)**-130 < RATE*D(2)**-80)
    assert ratio*RATE > D(2)**-27
    # Singular correction for a short signed range.
    log_max = (D("1.782")*(40*LN2+D(".5")/(40*LN2))/(3*BOOST)).ln()
    tail = D(R+8)/(40*(2**40-1))
    assert (log_max+tail).exp() < 4
    log_mean = 2*PRIME_TAIL+(PRIME_TAIL+log_max)/(N-1)+tail
    mixed = ((1+D(1)/1024)*PRIME_TAIL).exp()
    base = prime_sieve_constant(G-ELL, RATE)
    pair = base*(1+3*log_mean/D(4).ln())*mixed+(D(2)**-100+D(2)**-160)/RATE**2
    alpha = PI_UPPER**2/9*prod(1-1/D(p*p) for p in SMALL)-1
    false = alpha*3/((2*R-120)*LN2)+D(2)**-130*(1+60*LN2)+D(2)**-60+D(2)**-160
    assert false/RATE < D(".00013") and pair < D("32.06")
    print("new pair, log mean, false", float(pair), float(log_mean), float(false/RATE))
    cap = G//2+2**17+1270
    squares = NEW_HEIGHT-2
    assert (2*BOOST*110*N).ln()-D(2)*2**34/G < -260*LN2
    assert (1-1/(2*BOOST))**512 < D(2)**-90
    z = BOOST*RATE*N
    for charge in (D("32.4"), D("32.18"), D("32.06")):
        good, bad = z-charge*z*z, D(".00013")*z
        odd = good+bad

        def floor(b):
            return good*(1-(1-odd)**b)/odd-LOSS-DIGIT_LOSS-D(2)**-78

        blocks = next(b for b in range(1, 111) if floor(b) >= D(".5"))
        calls = blocks+WIDTH-1
        assert calls <= 110 and floor(blocks-1) < D(".5")
        budget = YEAR-75*86400-4700*blocks-1-D(".0010003")*blocks*N
        budget -= 2*(squares*D(".0066899224")+1)+D(".005")*cap
        size = blocks*((G+511*ELL+7)//8)
        print("K, blocks, calls, slots, floor before/after", charge, blocks, calls,
              blocks*N, float(floor(blocks-1)), float(floor(blocks)))
        print("bytes, cap, squares, seconds, per call", size, cap, squares,
              float(budget), float(budget/calls))
    assert A % 2 == 0
    print("section levels, log2 sparse terms lower", A//2, 3*R//4-A//2-220-WIDTH)


if __name__ == "__main__":
    hard_blocks()
    new_calendar()
    conics()
    data, layers = coefficients()
    recurrences(data, layers)
    bilateral(data)
    certificates()
