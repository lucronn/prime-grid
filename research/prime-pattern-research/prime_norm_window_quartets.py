"""Shared dyadic residues, paired tags, conditional selection and proof pricing."""

from collections import Counter
from decimal import Decimal as D, getcontext
from itertools import product
from math import gcd, prod

import numpy as np
from flint import fmpz

from prime_norm_window_affine import split_exists
from prime_norm_window_bilateral import (
    ALPHA, BOOST, ELL, LN2, LOSS, PI_UPPER, PRIME_TAIL, R, SMALL, WHEEL, YEAR,
    prime_sieve_constant, shift_code, triangle,
)

getcontext().prec = 55
A = 2*R//3+29
K = 2*R-2*A-220
G = 2*R-A-5
N = 65535
HEIGHT = 2*R+19
EPSILON = D("0.000001")
MARGINAL = D("18.05")
CONDITIONAL = D(73)
RATE = 3/((2*R+19)*LN2)
MEAN = N*BOOST*RATE


def wheel_and_proof():
    r, a, k = 24, 17, 4
    wheel = 5
    scale = 1 << a
    step = 15 << 14
    n = 7
    m = (2*n-1)*step
    power = 1 << (a+k-2)
    size = wheel << 8
    stats = Counter()

    def labels(u):
        base = (1 << (2*r))+scale*(3+18*u)+1
        return [base+24*(triangle(m)-triangle(m-4*step*i)) for i in range(n)]

    passing = {u for u in range(size) if labels(u)[0] % wheel}
    all_starts = set()
    for low in range(1 << k):
        starts = []
        for c in range(wheel):
            if not labels(c)[0] % wheel:
                continue
            v = (c-low)*pow(1 << k, -1, wheel) % wheel
            starts.extend(low+((v+wheel*h) << k) for h in range(size//(wheel << k)))
        assert len(starts) == len(set(starts)) == len(passing)//(1 << k)
        all_starts.update(starts)
        residues = [tuple((x-17)//72 for x in labels(u)) for u in starts]
        assert len({tuple(t % power for t in row) for row in residues}) == 1
        assert len({t % power for t in residues[0]}) == n
        assert len({t % (scale//4) for t in residues[0]}) == 1
        other = next(row for row in residues if (row[0]-residues[0][0]) % (2*power))
        tags = [1]
        for _ in range(1, n):
            tags.append(shift_code(tags[-1], 1, 11))
        for weights in ([1]*n, tags):
            for group in ([residues[0], other], [residues[0], other]*2,
                          [residues[0], residues[0]], [residues[0]]):
                for period in (power, 2*power):
                    terms = Counter()
                    for row in group:
                        for target, word in zip(row, weights):
                            terms[target % period] ^= word
                    expected = len(group) == 1 or (period == 2*power and len(group) == 2
                                                    and group[0] != group[1])
                    assert any(terms.values()) == expected
                    stats["projection"] += 1
        for u in starts:
            for label in labels(u):
                assert label % 72 == 17 and label % wheel and label < 1 << 49
                assert (label-1) % (2*scale) == scale
                t, s = divmod((label-1)//scale, scale)
                assert t < 1 << 15
                prime = bool(fmpz(label).is_prime())
                for witness in (3, 6):
                    euler = pow(witness, (label-1)//2, label) == label-1
                    assert (euler and not split_exists(s, t)) == prime
                    assert not (euler and s > 1 << 15) or prime
                stats["prime skipped"] += prime and s <= 1 << 15
                stats["prime accepted"] += prime and s > 1 << 15
                stats["labels"] += 1
    assert all_starts == passing and stats["prime skipped"] and stats["prime accepted"]
    print("wheel, projection and proof", len(all_starts), dict(stats))


def characters():
    # Units modulo 18*2^e are C6 x C2 x C_(2^(e-2)).
    stats = Counter()
    for a, k in ((3, 2), (5, 3), (7, 3)):
        modulus = 18 << (a+k)
        dyadic = modulus//9
        positions = {}
        for i, sign, j in product(range(6), range(2), range(dyadic//4)):
            low = (-1)**sign*pow(5, j, dyadic) % dyadic
            x = low+dyadic*((pow(2, i, 9)-low)*pow(dyadic, -1, 9) % 9)
            positions[x] = (i, sign, j)
        assert len(positions) == modulus//3
        values = np.zeros((6, 2, dyadic//4))
        for number in range(5*modulus+1, 11*modulus):
            if gcd(number, modulus) == 1 and fmpz(number).is_prime():
                values[positions[number % modulus]] += 1
        transforms = np.fft.fftn(values)
        transforms[0, 0, 0] = 0
        errors = values-values.mean()
        parseval = np.sum(abs(transforms)**2)/values.size
        assert abs(parseval-np.sum(errors**2)) < 1e-8
        selected = [(1+(3+18*i)*(1 << a)) % modulus for i in range(1 << k)]
        assert len(set(selected)) == len(selected)
        restricted = sum(errors[positions[x]]**2 for x in selected)
        assert 0 < restricted <= parseval
        stats["classes"] += len(positions)
        stats["restricted"] += len(selected)
    print("characters", dict(stats))


def helper_control():
    guards = (5, 7, 13, 149)
    p = prod(guards)
    square = p*p
    depth = G-33
    assert D(WHEEL)/2**ELL*2**33 > square
    assert all(prime in SMALL and prime % 8 in (5, 7) for prime in guards)
    q = 3*WHEEL*pow(2, R-1428, square) % square
    power = pow(2, A, square)
    constant = pow(2, 2*R, square)+3*power+1
    offset = (48*q-constant)*pow(18*power, -1, square) % square
    for low in (0, 1, 517, 732617):
        top = (offset-low)*pow(2, -depth, square) % square
        assert (constant+18*power*(low+pow(2, depth, square)*top)-48*q) % square == 0
    m = q*(2*N-1)
    assert p > N
    for i in range(N):
        label = 48*q+24*(triangle(m)-triangle(m-4*q*i))
        assert (label-48*q*(1+i)) % square == 0
        assert any(label % t == 0 and label % (t*t) for t in guards)
    assert D(WHEEL)/2**ELL < D(".96")
    assert 2+12*(3*D(".96")*2**6)**2 < 72*6000
    assert 8000 < 128**2//2
    print("helper", p, A+depth-2, N)


def select(mask, groups, width):
    """Return the chosen leaf from the all-right groups and odd left descents."""
    offset = 0
    for size in groups[:-1]:
        group = (mask >> (width*offset)) & ((1 << (size*width))-1)
        if group.bit_count() % 2:
            while size > 1:
                left = size//2
                if (group & ((1 << (left*width))-1)).bit_count() % 2:
                    size = left
                else:
                    group >>= width*left
                    offset += left
                    size -= left
            return offset
        offset += size
    return offset


def terminal():
    stats = Counter()
    for width in (2, 4):
        groups = (2, 1, 1)
        for mask in range(1 << (4*width)):
            picked = select(mask, groups, width)
            leaf = (mask >> (width*picked)) & ((1 << width)-1)
            odd = any(((mask >> (width*base)) & ((1 << (width*count))-1)).bit_count() % 2
                      for base, count in ((0, 2), (2, 1), (3, 1)))
            assert leaf.bit_count() % 2 == odd
            stats["patterns"] += 1
            stats["all right"] += picked == 3
        for marks in product(range(8), repeat=width):
            present = [bool(v) for v in marks]
            word = 0
            for v in marks:
                word ^= v
            if width == 4:
                first = present[0] ^ present[1]
                second = present[0] ^ present[2]
                index = 2*int(not first)+int(not second)
                base = index & 2
                pair_word = marks[base] ^ marks[base+1]
                if sum(present) == 1:
                    assert marks[index] == pair_word == word != 0
                else:
                    stats["different tags"] += pair_word != word
            elif sum(present) == 1:
                assert word in marks and word
            stats["tag patterns"] += 1
        for counts in product(range(5), repeat=width):
            count = sum(counts)
            factorial = sum(x*(x-1) for x in counts)
            factorial += sum(x*y for i, x in enumerate(counts)
                             for j, y in enumerate(counts) if i != j)
            assert factorial == count*(count-1)
            assert (count == 1) >= count-factorial+3*(count >= 3 and count % 2)
            stats["counts"] += 1
    assert stats["different tags"]
    print("selection", dict(stats))


def bounds():
    theta = D(WHEEL)/2**ELL
    assert A % 6 == 5 and theta > D(".957")
    assert (pow(2, 2*R, 72)+3*pow(2, A, 72)+1) % 72 == 17
    assert 2*R-2*A-K == 220 and G-ELL-K >= A-K-1
    assert A < R-1424 and R-1409 < A+K
    assert 42*N*(3*theta/2**11)**2 > 2
    assert 2+12*(3*2**6)**2 < 2**19
    assert theta*RATE*(1-EPSILON) > D(2)**-27

    # Character error, in units of the prime main term, averaged over low classes.
    rms = D(2)**(D(41)+D("9.5")+5-110)/(3*theta)
    bias = 4*D(2)**-64*2**19/(18*theta/32)
    zero_sum = 65*48*2**28+96*(2*2**28+2)
    assert zero_sum < 2**41-10 and bias < D(2)**-41
    assert HEIGHT*LN2 < 2**28 and D(HEIGHT)/D(2*R) < 1+D("6e-8")
    assert rms < D(2)**-55
    assert 2*N*(rms/D("8e-7"))**2 < D(2)**-36
    # At most log_2(Y)*Y^(1/3) powers of exponent at least three in the band.
    assert 2*HEIGHT*2**28*D(2)**(D(HEIGHT)/3-(G-K)) < D(2)**-150
    print("a k g depth supply", A, K, G, A+K-2, G-K-27)
    print("relative RMS, bias, shared tail", float(rms), float(bias),
          float(2*N*(rms/D("8e-7"))**2))

    tail = D(R+10)/(40*(2**40-1))
    log_max = (D("1.782")*(40*LN2+D(".5")/(40*LN2))/(3*BOOST)).ln()
    assert (log_max+tail).exp() < 4
    log_mean = 2*PRIME_TAIL+(PRIME_TAIL+log_max)/(N-1)+tail
    correction = 1+3*log_mean/D(4).ln()
    marginal = prime_sieve_constant(G-ELL, RATE)*correction
    fixed = prime_sieve_constant(G-ELL-K, RATE)*correction
    assert marginal < MARGINAL and fixed < CONDITIONAL
    alpha = PI_UPPER**2/9*prod(1-1/D(p*p) for p in SMALL)-1
    false = alpha*3/((2*R-120)*LN2)+D(2)**-128*(1+60*LN2)+D(2)**-60+D(2)**-159
    assert false/RATE < ALPHA
    print("sieve marginal, conditional, false", float(marginal), float(fixed), float(false/RATE))


def score(width, blocks):
    pairs = blocks//width
    rest = (64, 32, 16, 8, 4, 2, 1, 1)
    rest = rest[width.bit_length()-1:]
    groups = (pairs-sum(rest), *rest)
    assert all(1 <= n <= 2**(len(groups)-2-i) for i, n in enumerate(groups[:-1]))
    for slot in range(blocks):
        assert select(1 << slot, groups, width) == slot//width
    low, high = MEAN*(1-EPSILON), MEAN*(1+EPSILON)
    gross = width*low-width*(width-1)*high**2
    bad = width*CONDITIONAL*MEAN**2
    assert 0 < gross-bad < gross < width*high
    limit = 1-2*width*high
    derivative = sum(D(m)*limit**(m-1)*prod((1+limit**d)/2 for j, d in enumerate(groups)
                                          if j != i) for i, m in enumerate(groups))
    assert 4*derivative > pairs

    def tree(q):
        return 1-prod((1+(1-2*q)**m)/2 for m in groups)

    credit = tree(gross)+(tree(gross-bad)-tree(gross))*MARGINAL/CONDITIONAL
    if width == 1:
        credit = tree(gross-MARGINAL*MEAN**2)
    net = credit-LOSS-ALPHA*blocks*MEAN-sum(D(2)**-e for e in (36, 43, 78, 260))
    print("groups", groups, "derivative, gross, net", float(derivative), float(credit), float(net))
    return net


def calendar(blocks, attempts, shared=True):
    slots = blocks*N
    residual = HEIGHT-2*A
    assert residual < A and K+1 <= residual
    assert slots < 2**24 and slots*D(2)**(residual-A) < D(2)**-43
    assert blocks*(1-D(".957")/BOOST)**512 < D(2)**-78
    assert 5*slots*(-D(2)*150000**2/G).exp() < D(2)**-260
    cap = G//2+150000+23
    squares = HEIGHT-2
    primary = 1+squares*D(".0066899224")+D(".002")*cap
    replay = 1+squares*D(".0066899224")+D(".003")*cap
    left = YEAR-75*86400-4700*blocks-D(".0010003")*slots-attempts
    left -= attempts*primary+replay
    common = K if shared else 0
    size = (common+7)//8+blocks*((G-common+511*ELL+7)//8)
    print("blocks slots bytes cap residual", blocks, slots, size, cap, residual)
    print("primary replay left", float(primary), float(replay), float(left))
    assert left > 16_000_000


if __name__ == "__main__":
    wheel_and_proof()
    characters()
    helper_control()
    terminal()
    bounds()
    for width, blocks, attempts in ((1, 240, 1), (2, 242, 2), (4, 244, 1)):
        assert score(width, blocks-width) < D(".5") < score(width, blocks)
        calendar(blocks, attempts, width > 1)

