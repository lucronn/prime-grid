"""Complete ternary theta batches on one random multiplier per short list."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_cartier import ideal_points
from quadratic_line_cubes import B, EXCEPTION_MASS, W
from quadratic_line_proth_fold import ALLOWANCE, K_BITS, LOW, X_BITS, error_bound, roots
from quadratic_theta_block import theta
from structure import primes_through


H = 755_450
PAIR = Q("4.75e-12")


def triangular(i):
    return i*(i+1)//2


def dyadic_high_words(k, stats):
    """One histogram for all odd multipliers at this miniature height."""
    width = 2*4**k
    a = width-1
    counts = np.zeros(width, dtype=np.int64)
    mask = width//8-1
    for start in range(1, width, 2**15):
        y = np.arange(start, min(start+2**15, width), 2, dtype=np.int64)
        square = y*y
        h = np.zeros_like(y)
        for _ in range(mask.bit_length()):
            h = (-square-2*h*h) & mask
        x = 1+4*h
        assert all(x[j] == roots(int(y[j]), width)[0] for j in (0, -1))
        for lift in (x, width-x, width//2+x, width//2-x):
            loss = a*a-lift*lift-8*square
            assert np.all(loss % width == 0)
            positions = loss[loss > 0]//width
            np.add.at(counts, positions, 1)
            stats["lift cells"] += len(y)
    return counts


def query_controls(tape, slopes, flags, stats):
    n = len(slopes)
    for bits in range((n-1).bit_length()+1):
        step = 2**bits
        for residue in range(min(n, step)):
            chosen = range(residue, n, step)
            indices = [triangular(i) for i in chosen]
            answer = sum(int(tape[j]) for j in indices) % 2
            assert answer == sum(flags[residue::step]) % 2
            stats["residue queries"] += 1
            stats["odd answers"] += answer
            if len(chosen) > 1:
                stats["lost last"] += flags[chosen[-1]]
    if sum(flags) % 2:
        address = 0
        for bit in range((n-1).bit_length()):
            tested = range(address, n, 2**(bit+1))
            if sum(int(tape[triangular(i)]) for i in tested) % 2 == 0:
                address += 1 << bit
        assert address < n and flags[address]
        stats["descents"] += 1


def miniature():
    stats = Counter()
    for k in range(4, 10):
        width = 2*4**k
        a = width-1
        hist = dyadic_high_words(k, stats)
        for wheel, u in product((1, 7), range(1, 12, 2)):
            z = (1 << k)*wheel*u
            scale = (wheel*u)**2
            limit = isqrt((a*a-1)//(2*z*z))
            slopes = range(1, limit+1, 2)
            if not slopes:
                continue
            last = (a*a-2*z*z-1)//(16*z*z)
            tape = hist[scale::8*scale][:last+1] % 2
            assert len(tape) == last+1
            flags = []
            for i, t in enumerate(slopes):
                n = a*a-2*(z*t)**2
                assert n == a*a-2*z*z-16*z*z*triangular(i)
                assert n > 1 and isqrt(n)**2 != n
                points = ideal_points(n)
                if k <= 6:
                    assert set(theta(n)) == points
                    stats["direct labels"] += 1
                flag = sum(y % 2 for _, y in points) % 2
                assert tape[triangular(i)] == flag
                assert all(x*x+8*y*y+2*(z*t)**2 == a*a for x, y in points)
                flags.append(flag)
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(2, (n-1)//4, n) == n-1)
                if prime:
                    assert flag
                    stats["base three misses"] += pow(3, (n-1)//2, n) != n-1
                stats["primes"] += prime
                stats["composite marks"] += flag and not prime
                stats["imprimitive"] += gcd(a, z*t) != 1
            if k <= 6:
                for j, value in enumerate(tape):
                    n = a*a-2*z*z-16*z*z*j
                    assert value == sum(y % 2 for _, y in theta(n)) % 2
                    stats["direct tape"] += 1
            query_controls(tape, slopes, flags, stats)
            stats["batches"] += 1
            stats["labels"] += len(flags)
            stats["tape bits"] += len(tape)
            stats["odd totals"] += sum(flags) % 2
            stats["even nonempty"] += bool(sum(flags)) and sum(flags) % 2 == 0
            # Counting t of both signs doubles every multiplicity.
            assert sum(flags+flags) % 2 == 0
    assert all(stats[key] for key in ("lost last", "base three misses", "composite marks",
                                      "odd totals", "even nonempty", "imprimitive"))
    print("Ternary coefficients and lookup", dict(stats))


def radius_controls():
    stats = Counter()
    for k, wheel, r in product((18, 24, 30), (1, 7), range(1, 6)):
        h = wheel.bit_length()
        length_bits = k-h-2*r-10
        if length_bits < 0:
            continue
        n = 2**r
        width = 2*4**k
        a = width-1
        floor = isqrt(width//(2*n*wheel)**2)
        start = floor+1+(floor % 2)
        assert start % 2 and ((start-2)*2*n*wheel)**2 < width < (start*2*n*wheel)**2
        for u in {start, start+2*(2**length_bits-1)}:
            z = (1 << k)*wheel*u
            assert (4*n-1)**2*2*z*z < 4*a*a < (4*n)**2*2*z*z
            assert (a*a-2*z*z-1)//(16*z*z) < n*n//2
            assert a*a-2*(z*(2*n+1))**2 < 0
            for t in range(1, 2*n, 2):
                label = a*a-2*(z*t)**2
                assert 4*n*label > a*a and label % (2*width) == 1+width
                assert isqrt(label)**2 != label
                assert bool(fmpz(label).is_prime()) == (pow(2, (label-1)//4, label) == label-1)
                stats["labels"] += 1
            stats["endpoints"] += 1
    print("Complete interval checks", dict(stats))


def root_controls():
    stats = Counter()
    for p in primes_through(127)[1:]:
        for a, z in ((1, 2), (p, 2), (1, 2*p), (p, 2*p)):
            step = {t: {i for i in range(p) if (a*a-2*(z*t*(5+2*i))**2) % p == 0}
                    for t in range(1, 26, 2)}
            for t, s in combinations(step, 2):
                actual = len(step[t] | step[s])
                if a % p == 0:
                    expected = p if z*t*s % p == 0 else 1
                elif z % p == 0 or p % 8 in (3, 5):
                    expected = 0
                else:
                    expected = 2*len({v*v % p for v in (s, t)}-{0})
                assert actual == expected
                stats["pairs"] += 1
                stats["four"] += actual == 4
                stats["two"] += actual == 2
                stats["collisions"] += actual == 2 and z*t*s % p != 0
    for size in range(1, 33):
        for c in range(size+1):
            assert c-2*comb(c, 2) <= c % 2 <= (c > 0)
            assert c-comb(c, 2) <= (c > 0)
            stats["counts"] += 1
    assert stats["collisions"]
    print("Pair sieve controls", dict(stats))


def graph(max_bits=14):
    # Use the shortest interval and worst powers for n <= 2**max_bits.
    assert 1 <= max_bits <= 17
    slope_bits = max_bits+1
    index = K_BITS-H-2*max_bits-10
    v_floor = index-257
    ratio = X_BITS-(K_BITS+H-1)-index+1
    assert ratio == 2*max_bits+13
    assert (4*K_BITS-17)*arb(2).log()/arb(10).log() > 99_999_999
    assert 4*2**max_bits < 2**20
    auxiliary = [p for p in primes_through(25_000) if p >= 11 and p % 8 in (3, 5)]
    assert len(auxiliary) >= 1215 and 2**slope_bits < 11**6
    qbits = 1200*15
    assert Q(3, 5)**1200 < Q(1, 2**884)
    main = 2*ratio+300+1-884+28
    assert main < -410 and max(2*qbits, qbits+2*ratio+600)+2 < v_floor
    # t can contribute repeated odd primes to the weight period and the divisor sum.
    z_upper = K_BITS+H+slope_bits
    count = 41_003+slope_bits
    assert 2*z_upper < 2**28 and 1+2*z_upper*Q(7, 10) < 2**27
    assert 32_000_000+2*(H+slope_bits)+30_000_000 < v_floor-300
    corr = K_BITS-16_000_000+29
    m_upper = K_BITS-H+9_000_000
    phase = (m_upper+max(corr, m_upper-30_000_000)+3)//2
    assert m_upper+27-80_000_000 < phase
    aggregate = phase+28+2*qbits+28
    lowered = z_upper-4_000_000
    z_floor_reduced = K_BITS+H-1-4_000_000
    assert m_upper < 2*z_floor_reduced and K_BITS-4_000_000+1 < 2**27
    mixed = 1+lowered+3*count+27+55+28
    rest = 3*max(0, X_BITS-2*z_floor_reduced)+count+3
    assert max(aggregate, mixed, rest) < v_floor-410
    assert 2*ratio+8_000_000-9_000_000+28 < -410
    # Cubing at an odd prime power still has at most three roots for a unit.
    assert all(q > 3 for q in auxiliary)
    print("Reduced length floor, ratio, first main, Cauchy, intermediate and remaining",
          v_floor, ratio, main, aggregate, mixed, rest)
    error_bound(index, v_floor)


def pair_bound():
    level = 41_000_000
    extra = EXCEPTION_MASS*B/(B-1)
    assert Q("9.636613")/(1-extra) < Q("9.638")
    ideal = arb(".3115")*(level//2-20)*arb(2).log()
    assert ideal/arb("9.638") > 459_000
    assert 2*level+6*25+256 < K_BITS-H-2*14-10
    assert 1+level*Q(7, 10) < 2**25
    pair = 1/((1-Q(5, B))*459_000**2)+Q(1, 2**256)
    assert pair < PAIR
    print("Single normalization and pair cap", (ideal/arb("9.638")).str(14), float(pair))


def to_ball(value):
    return arb(value.numerator)/value.denominator


def chance(n, batches, parity):
    single = n*LOW-(2 if parity else 1)*comb(n, 2)*PAIR
    risk = ALLOWANCE*batches*n/W
    return 1-(1-to_ball(single))**batches-to_ball(risk)


def decoder_controls():
    # 0 empty, 1/2 true singleton/pair, 3/4 false pair/singleton.
    checks = improved = 0
    for weights in ((4, 1, 2, 1, 1), (2, 2, 1, 1, 0), (1, 2, 0, 1, 1)):
        p = [Q(w, sum(weights)) for w in weights]
        good = p[1]+p[2]
        for batches in range(1, 6):
            priority = first = Q()
            for outcomes in product(range(5), repeat=batches):
                mass = prod(p[v] for v in outcomes)
                single = next((v for v in outcomes if v in (1, 4)), 0)
                pair = next((v for v in outcomes if v in (2, 3)), 0)
                priority += mass*((single or pair) in (1, 2))
                first += mass*(next((v for v in outcomes if v), 0) in (1, 2))
                checks += 1
            safe = (1-p[4])**batches-(1-p[4]-good)**batches
            assert priority >= safe-comb(batches, 2)*p[2]*p[3]
            assert safe >= (1-p[4])**batches*(1-(1-good)**batches)
            improved += priority > first
    assert improved
    print("Decoder outcome words and strict priority gains", checks, improved)


def scalar_price(n, batches):
    beta = comb(n, 2)*PAIR
    lower = n*LOW-beta
    # A bad singleton uses at least six pairs, and contributes two units of slack.
    worst = beta/6
    remain = 1-to_ball(lower+2*worst)
    derivative = 2*to_ball(1-batches*worst)*remain**(batches-1)-(1-remain**batches)
    assert derivative > 0
    pair_loss = comb(batches, 2)*beta**2/12
    return chance(n, batches, False)-to_ball(pair_loss)


def direct_price():
    # Outward-rounded projective product from the independent small-wheel census.
    lower = arb("24.69559772896266")*(1-arb(2)/2**20)/((4*K_BITS+2)*arb(2).log())
    upper = arb("24.69559772896267")*arb(".00003714").exp()/((4*K_BITS-17)*arb(2).log())
    trials = [int((-arb(2).log()/(-p).log1p()).ceil().unique_fmpz()) for p in (upper, lower)]
    print("Means per W and direct half-odds attempts", (W*lower).str(13), (W*upper).str(13), trials)
    for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*extra
        annual = [float((75*86400+Q(t, 1000)+(t+1)*path)/(365*86400)) for t in trials]
        print("Direct T4-years", annual)


def schedules():
    for parity in (False, True):
        for r in (12, 13, 14):
            n = 2**r
            batches = W//n
            floor = chance(n, batches, parity)
            assert (floor > arb(".5")) == (r <= (12 if parity else 13))
            left, right = 0, 4*batches
            assert chance(n, right, parity) > arb(".5")
            while right-left > 1:
                mid = (left+right)//2
                if chance(n, mid, parity) >= arb(".5"):
                    right = mid
                else:
                    left = mid
            assert chance(n, left, parity) < arb(".5") <= chance(n, right, parity)
            print("Parity, r, W floor, crossing batches, slots, before, after",
                  parity, r, floor.str(12), right, n*right,
                  chance(n, left, parity).str(11), chance(n, right, parity).str(11))
    for r in (12, 13):
        n = 2**r
        index = K_BITS-H-2*r-10
        batches = W//n
        seed = (index+7)//8
        tape = n*n//16
        print("r, seed bits, bytes per seed, all seed bytes, tape peak and total",
              r, index, seed, batches*seed, tape, tape*batches)
        answer = scalar_price(n, batches)
        assert answer > arb(".5")
        lo, hi = 0, batches
        while hi-lo > 1:
            mid = (lo+hi)//2
            if scalar_price(n, mid) < arb(".5"):
                lo = mid
            else:
                hi = mid
        assert scalar_price(n, lo) < arb(".5") <= scalar_price(n, hi)
        print("One-word floor, first crossing, prior floor and crossing floor",
              answer.str(12), hi, scalar_price(n, lo).str(12), scalar_price(n, hi).str(12))
        for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
            path = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*extra
            spare = 290*86400-2*path-Q(W, 1000)
            print("Per complete tape, per parity including descent, per output bit (seconds)",
                  float(spare/batches), float(spare/(batches+r)), float(spare/(8*tape*batches)))


if __name__ == "__main__":
    ctx.threads = 1
    miniature()
    radius_controls()
    root_controls()
    decoder_controls()
    with ctx.workprec(128):
        graph()
        pair_bound()
        direct_price()
        schedules()
