"""Directed wheel bounds and two-marker controls on the 23-shift circle."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, prod

from prime_cube_trim import EPS, circuit_caps, exceptions, floor_functions
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_riesel import trace_ladder
from quadratic_line_radius_strip_singular_cancel_projection import Circle
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, pairs, trial
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import H, K as HEIGHT
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses, triangular
from structure import primes_through


SLOTS = 2**23
CAPS = circuit_caps(23)
SCALE = 2**80
INFLATE = 1+F(1, 10**12)
LOG_LO = F("0.69314718055994530941")
LOG_HI = F("0.69314718055994530942")
assert LOG_LO < log_interval(3)[0] < log_interval(3)[1] < LOG_HI


def prefix_data(primes):
    """Stream the odd bit length and a common lower approximation to m/phi(m)."""
    ratio = SCALE
    mantissa = ceiling = 1
    exponent = 0
    for q in primes:
        ratio = ratio*q//(q-1)
        if q != 2:
            mantissa *= q
            ceiling *= q
            trim = max(0, mantissa.bit_length()-80)
            mantissa >>= trim
            ceiling = (ceiling+(1 << trim)-1) >> trim
            exponent += trim
        assert mantissa.bit_length() == ceiling.bit_length()
        yield q, exponent+mantissa.bit_length(), ratio


def independent_check(primes, data):
    """Second wheel ratio via the reciprocal, rounded once at each block."""
    vlo = vhi = SCALE
    for i in range(0, len(primes), 512):
        block = primes[i:i+512]
        a, b = prod(q-1 for q in block), prod(block)
        vlo = vlo*a//b
        vhi = (vhi*a+b-1)//b
    lower = F(data[2], SCALE)
    assert lower <= F(SCALE, vlo)
    assert F(SCALE, vhi) <= lower*INFLATE
    assert F(SCALE, vlo)/LOG_LO <= INFLATE*lower/LOG_HI
    return float(lower)


def density(row):
    low = F(row[2], SCALE)/(H*LOG_HI)
    return low, low*INFLATE


def marker_losses(n, q, high):
    ordinary = n*(high*F(H, H-258)/q+F(1, 2**127))
    alias = (SLOTS-1)*((1+EPS)*high**2+2*(1+EPS)*high/2**42)
    return ordinary, alias


def floors(n, row):
    q, _, _ = row
    low, high = density(row)
    _, net = floor_functions(CAPS, low, high)
    first = net(n, 0)
    ordinary, alias = marker_losses(n, q, high)
    return first, first-ordinary, first-ordinary-alias


def increasing(n):
    """Certificate in x=n*p_low. Bound the derivative on ten short intervals."""
    assert n in (SLOTS, 7*SLOTS//8)
    d4, d5, d6, d7 = (exceptions(n, r, CAPS) for r in range(4, 8))
    credit = {1: 1-EPS, 4: (1-EPS)*2*F(comb(n, 4)-d4, n**4),
              6: (1-EPS)*9*F(comb(n, 6)-d6, n**6)}
    debit = {2: (1+EPS)*F(comb(n, 2), n**2),
             5: ((1+EPS)*5*comb(n, 5)+62_500*d5)/n**5,
             7: ((1+EPS)*14*comb(n, 7)+56_000_000*d7)/n**7}
    debit = {j: v*INFLATE**j for j, v in debit.items()}
    debit[1] = INFLATE*(F(H, (H-258)*1129)+F(2*(SLOTS-1), n*2**42)*(1+EPS))
    debit[2] += (SLOTS-1)*(1+EPS)*(INFLATE/n)**2
    for i in range(10):
        left, right = F(i, 10), min(F(i+1, 10), F(".905"))
        pos = sum(j*v*left**(j-1) for j, v in credit.items())
        neg = sum(j*v*right**(j-1) for j, v in debit.items())
        assert pos-neg > F(".1")


def proof_price(row, count):
    q, width, _ = row
    ell = width+457+width % 2
    assert ell % 2 and ell <= 2_000_000
    d = HEIGHT-ell
    anchor = HEIGHT+ell-width-8
    assert 3*(d-1) > H and 3*ell+24-HEIGHT <= -160_096_380
    assert anchor+115 < 102*2**21
    prefix, tail = H-d-1, d-2
    squares = 2*(2*prefix+tail)
    linear = 2*(4*prefix+tail+2)
    base = 290*86400-7200
    full = base-squares*SQUARE
    print("price cutoff, w, ell, seed bits, offset bits", q, width, ell, anchor+23*195, width+23*103+6)
    print("combined squares, linear, seconds left, per tag", squares, linear, int(full-F(linear, 1000)),
          int(full), float((full-F(linear, 1000))/count), float(full/count))
    mixed = linear-prefix-2
    print("mixed linear cap, acquisition seconds at 1ms", mixed, int(full-F(mixed, 1000)))
    signed = 2*(3*prefix+tail)
    print("two trace-three paths, hours, seconds left at 1ms", signed,
          float((squares*SQUARE+F(signed, 1000))/3600), int(full-F(signed, 1000)))


def wheel_checks():
    primes = primes_through(2**20)
    data = list(prefix_data(primes))
    assert len(primes) == 82_025 and data[188][:2] == (1129, 1590)
    assert len(primes)*F(1, SCALE) < F(1, 10**18)
    assert density(data[-1])[1]*SLOTS < F(".905")
    for n in (SLOTS, 7*SLOTS//8):
        increasing(n)
        for column in (0, 1, 2):
            a, b = 188, len(data)-1
            assert floors(n, data[a])[column] < F(1, 2)
            if floors(n, data[b])[column] <= F(1, 2):
                print("no wheel through 2^20 reaches target for", n, column)
                continue
            while b-a > 1:
                mid = (a+b)//2
                if floors(n, data[mid])[column] > F(1, 2):
                    b = mid
                else:
                    a = mid
            left = floors(n, data[a])[column]
            right = floors(n, data[b])[column]
            assert left <= F(1, 2) < right
            print("column, first wheel, slots, count, predecessor", column, data[b][0], n, b+1,
                  data[a][0], float(left), float(right))
            if column == 2:
                proof_price(data[b], n)

    for limit in (1129, 2**19, 2**20):
        count = sum(q <= limit for q in primes)
        row = data[count-1]
        ratio = independent_check(primes[:count], row)
        low, high = density(row)
        print("cutoff, count, width, ratio, mean", limit, count, row[1], ratio, float(low*SLOTS))
        print("ordinary and 46-bit alias costs", *map(float, marker_losses(SLOTS, row[0], high)))
        for n in (SLOTS, 7*SLOTS//8):
            print("n, primitive, ordinary, compressed", n, *map(float, floors(n, row)))
        if limit == 1129:
            continue
        proof_price(row, SLOTS)
        for blocks in range(1, 257):
            n = blocks*2**15
            if n*high <= F(1, 2):
                continue
            if floors(n, row)[-1] > F(1, 2):
                print("first block prefix, predecessor and floor", blocks, n,
                      float(floors(n-2**15, row)[-1]), float(floors(n, row)[-1]))
                break


def decode_checks():
    for half in (3, 5, 23):
        field = Circle(half)
        n = 1 << half
        h = (n+1)//3
        basis = artin_schreier_basis(field)
        slots = range(n) if half < 23 else (0, 1, 2, h-1, h, h+1, 2*h-1, 2*h, 2*h+1, n-2, n-1)
        tags = {i: field.power(2, i) for i in slots}
        assert all(decode(field, basis, t) == {t} for t in tags.values())
        bad = omitted = total = 0
        for i, j in combinations(slots, 2):
            answer = tags[i] ^ tags[j]
            roots = decode(field, basis, answer)
            collision = (j-i) % h == 0
            assert (len(roots) == 1) == collision
            if collision:
                bad += 1
                omitted += answer == field.power(2, n)
            else:
                assert roots == {tags[i], tags[j]}
            total += 1
        if half < 23:
            assert (bad, omitted) == (n-1, 1)
        else:
            assert bad and omitted
        print("half, pair checks, ambiguous, missing singleton", half, total, bad, omitted)


def trace_three(d, c, n):
    v, w = 3, 7
    for digit in bin(c)[3:]:
        odd = ((w-v)**2+2) % n
        if digit == "0":
            v, w = (v*v-2) % n, odd
        else:
            v, w = odd, (w*w-2) % n
    for _ in range(d-2):
        v = (v*v-2) % n
    return v


def signed_replay(d, c, n):
    pair = [3, n-7]
    for j in reversed(range(c.bit_length()-1)):
        bit = (c >> j) & 1
        odd = (sum(pair)**2+2) % n
        even = (2-pair[bit]**2) % n
        pair[bit] = even
        pair[1-bit] = odd
    result = pair[0]
    for _ in range(d-2):
        result = (2-result*result) % n
    return result


def wheel_panels():
    field = Circle(3)
    tags = [field.power(2, i) for i in range(8)]
    primes = (137, 167, 263)
    p = prod(primes)
    stats = Counter()
    for k in (8, 9, 10):
        x = 1 << (2*k)
        _, _, ordinary, primitive = triangular(k, p)
        for w, d in ((15, 3), (105, 3), (15, 5)):
            m = 2*w*2**d
            for residue in (1, 2):
                c0 = next(c for c in range(1, 2*w, 2) if (c*2**d-1) % (w//5) == 1
                          and (c*2**d-1) % 5 == residue)
                anchor = m*((3*x+4*m-1)//(4*m))+2**d*c0-1
                for b in (1, 2):
                    _, lows, shifts = addresses(m, 8*x, 128, primes, (1, 1, b))
                    for a in range(3):
                        base = anchor+m*a
                        assert base+m*shifts[-1] < x
                        target = p*((base-7)//8) % x
                        direct = [0, 0]
                        cyclic = [0, 0]
                        wrong = 0
                        for i, step in enumerate(shifts):
                            value = base+m*step
                            assert value % 24 == 7 and value % 5 == residue and gcd(value, w) == 1
                            index = (target-lows[i]//8) % x
                            assert index == p*((value-7)//8) % x
                            raw = pairs(value) % 2
                            clean = sum(gcd(u, v) == 1 for u, v in eisenstein(value)) % 2
                            assert (ordinary[index], primitive[index]) == (raw, clean)
                            direct[0] ^= tags[i]*raw
                            direct[1] ^= tags[i]*clean
                            cyclic[0] ^= tags[i]*ordinary[index]
                            cyclic[1] ^= tags[i]*primitive[index]
                            wrong ^= tags[i]*ordinary[(target+lows[i]//8) % x]
                            stats["visits"] += 1
                        assert direct == cyclic
                        stats["wrong offset sign"] += wrong != direct[0]
                        stats["words"] += 2
    print("toy circles", dict(stats))
    assert stats["wrong offset sign"]


def proof_checks():
    stats = Counter()
    for d in (7, 9, 11, 13):
        unit = 1 << d
        for c in range(1, 3*unit, 6):
            n = unit*c-1
            if n % 5 not in (1, 2):
                continue
            if min(c % unit, -c % unit) < 4:
                continue
            prime = trial(n)
            assert (trace_ladder(d, c, n) == 0) == prime
            primary = trace_three(d, c, n)
            assert (primary+signed_replay(d, c, n)) % n == 0
            hit = primary == 0
            if n % 5 == 2:
                assert hit == prime
                stats["changed class"] += 1
                stats["changed primes"] += prime
            else:
                assert not hit or not prime
                stats["original primes missed by trace three"] += prime
    assert stats["changed primes"] and stats["original primes missed by trace three"]
    print("trace controls", dict(stats))


if __name__ == "__main__":
    wheel_checks()
    decode_checks()
    wheel_panels()
    proof_checks()
