"""Local arithmetic and separated summaries for the binary-constant prime search."""

from collections import Counter
from itertools import product
from math import isqrt, prod
from random import Random

from prime_norm_window_binary import count_signed
from prime_norm_window_ternary_pair import binary_rank
from prime_norm_window_turns import WIDTHS
from structure import primes_through


def above_wheel():
    lower = 1 << 25
    upper = lower+16384
    small = primes_through(isqrt(upper))
    primes = [q for q in range(lower+3, upper, 4) if all(q % p for p in small)]
    assert len(primes) >= 112
    return primes[:112]


def coefficients(primes, base, step, origin, slope, stride):
    """CRT increments making a translated intercept inert and slope zero."""
    period = prod(q*q for q in primes)
    result = []
    for q in primes:
        q2 = q*q
        complement = period//q2
        mask = complement*pow(complement, -1, q2)
        delta_a = (base+step*origin-q)*pow(step, -1, q2)
        delta_b = (1+stride*slope)*pow(stride, -1, q2)
        result.append((delta_a*mask % period, delta_b*mask % period))
    return period, result


def offset(index, period, basis):
    a = b = 0
    for bit, (x, y) in enumerate(basis):
        if index >> bit & 1:
            a += x
            b += y
    return a % period, b % period


def label(base, step, stride, origin, slope, j):
    return base+step*(origin+j*(1+stride*slope))


def physical():
    primes = above_wheel()
    stride = prod(WIDTHS[:2])
    # Exercise the physical CRT primes and stride with small artificial inputs.
    step = 8*3**5*5*7
    base = step*17+13
    a, b = 517, 7123
    period, basis = coefficients(primes, base, step, a, b, stride)
    assert (period*3**72).bit_length() <= 5824
    assert 3**72 > 2**113
    assert 5824+66 <= 5890
    assert 5892+23+75+120-6528 < -400
    assert sum(WIDTHS)*2**89 < 2**112
    stats = Counter()
    random = Random(128)
    for bit, q in enumerate(primes):
        for _ in range(8):
            high = random.getrandbits(111-bit) << (bit+1)
            s = high+random.getrandbits(bit)
            t = high+(1 << bit)+random.getrandbits(bit)
            sa, sb = offset(s, period, basis)
            ta, tb = offset(t, period, basis)
            for j in (0, 1, WIDTHS[0]-1, WIDTHS[1]-1, random.randrange(WIDTHS[0])):
                shifted = label(base, step, stride, a+sa-ta, b+sb-tb, j)
                assert shifted % (q*q) == q
                stats["sites"] += 1
    print("translated CRT", primes[0], primes[-1], period.bit_length(), dict(stats))


def check_collision(matrix, states, modulus):
    """Use a subset collision against arbitrary additive characters."""
    seen = {}
    for mask in range(1 << len(states)):
        key = sum(v for i, v in enumerate(states) if mask >> i & 1) % modulus
        if key in seen:
            previous = seen[key]
            t = (previous ^ mask).bit_length()-1
            diff = [((mask >> i) & 1)-((previous >> i) & 1) for i in range(len(states))]
            assert sum(v*x for v, x in zip(diff, matrix[t])) % 2
            for character in range(modulus):
                values = [character*g % modulus for g in states]
                assert sum(v*x for v, x in zip(diff, values)) % modulus == 0
                discrepancies = [abs(2*v-modulus*x) for v, x in zip(values, matrix[t])]
                distances = [min(delta, 2*modulus-delta) for delta in discrepancies]
                assert sum(e*abs(v) for e, v in zip(distances, diff)) >= modulus
            return t
        seen[key] = mask
    raise AssertionError("expected a collision")


def draw_replay():
    stats = Counter()
    random = Random(204)
    step, stride = 8, 5
    limit = 3*(7*11)**2
    hist = count_signed(label(21, step, stride, limit, limit, 2))
    for primes in ((3, 7), (3, 11), (7, 11)):
        period = prod(q*q for q in primes)
        length = 1 << len(primes)
        for _ in range(64):
            rows = []
            for i, width in enumerate((3, 3, 1)):
                base = 5+8*i
                a = period+random.randrange(period)
                b = period+random.randrange(period)
                _, basis = coefficients(primes, base, step, a, b, stride)
                offsets = [offset(i, period, basis) for i in range(length)]
                rows.append((base, width, a, b, offsets))
            words = []
            for t in range(length):
                values = []
                for s in range(length):
                    code = 0
                    for base, width, a, b, offsets in rows:
                        sa, sb = offsets[s]
                        ta, tb = offsets[t]
                        assert 0 <= a+sa-ta < 3*period and 0 <= b+sb-tb < 3*period
                        flag = address = 0
                        for j in range(width):
                            n = label(base, step, stride, a+sa-ta, b+sb-tb, j)
                            if s < t:
                                q = primes[(t ^ s).bit_length()-1]
                                assert n % (q*q) == q and not hist[n]
                                unchanged = label(base, step, stride, a+sa-ta, b, j)
                                stats["frozen slope errors"] += bool(hist[unchanged])
                                stats["forced zeros"] += 1
                            assert hist[n] % 8 == 0
                            if hist[n]//8 % 2:
                                flag ^= 1
                                address ^= j+1
                        code = (code << 3)+(2*address+flag)
                    values.append(code)
                words.append(values)
            assert all(words[i][i] == words[0][0] for i in range(length))
            assert all(not words[t][s] for t in range(length) for s in range(t))
            for bit in range(9):
                if not words[0][0] >> bit & 1:
                    continue
                matrix = [[val >> bit & 1 for val in row] for row in words]
                assert binary_rank([sum(x << j for j, x in enumerate(row)) for row in matrix]) == length
                stats["full ranks"] += 1
                modulus = random.randrange(2, 1 << length)
                states = [random.randrange(modulus) for _ in range(length)]
                pivot = check_collision(matrix, states, modulus)
                stats["pivot "+str(pivot)] += 1
                # A single threshold can fit the forced triangle without small errors.
                for t in range(length):
                    for s in range(t+1):
                        phase = (2*length+s-t) % (4*length)
                        assert phase//(2*length) == matrix[t][s]
                        stats["threshold"] += 1
            stats["draws"] += 1
    assert stats["frozen slope errors"] and stats["full ranks"]
    print("legal draws", dict(stats))


def powers():
    stats = Counter()
    for b, target in product((3, 4, 9, 10, 31, 64), (1, 3, 7, 13)):
        mod = 16*b
        for a, slope, da, db in product(range(4), repeat=4):
            shifted = direct = 0
            for j in range(3):
                n = label(13, 24, 5, a, slope, j)
                delta = 24*(da+5*j*db)
                v = (-1)**j*target*(j+1)
                shifted += v*pow(2, n, mod)*pow(2, delta, mod)
                direct += v*pow(2, n+delta, mod)
            assert (shifted-direct) % mod == 0
            stats["signed weights"] += 1
    print("rational states", dict(stats))


def floor_control():
    """A rational sequence can interpolate the forced floor bits alone."""
    stats = Counter()
    for depth in (5, 7, 9):
        step = 8*3**depth
        power = 3**(depth+1)
        for primes in ((7, 11), (7, 11, 19), (7, 11, 19, 23)):
            length = 1 << len(primes)
            cycle = 81
            assert cycle > 2*length
            modulus = power*cycle
            unit = (pow(2, step, modulus)-1)//power
            assert unit % 3
            pivot = (modulus+1)//2
            residue = pivot+(pow(unit, -1, cycle)-pivot) % cycle
            origin = cycle*prod(q*q for q in primes)
            n = 13+step*origin
            numerator = residue*pow(2, -(n-4), modulus) % modulus
            period, basis = coefficients(primes, 13, step, origin, 0, 1)
            shifts = []
            for s in range(length):
                a, _ = offset(s, period, basis)
                a += period*((s-a)*pow(period, -1, cycle) % cycle)
                shifts.append(a)
            for t in range(length):
                for s in range(t+1):
                    site = n+step*(shifts[s]-shifts[t])
                    if s < t:
                        q = primes[(s ^ t).bit_length()-1]
                        assert site % (q*q) == q
                    phase = numerator*pow(2, site-4, modulus) % modulus
                    assert phase == residue+(s-t)*power
                    assert 2*phase//modulus == (t == s)
                    stats["forced floor bits"] += 1
                    stats["large errors"] += s < t and phase*4 > modulus
    assert stats["large errors"]
    print("floor control", dict(stats))


if __name__ == "__main__":
    physical()
    draw_replay()
    powers()
    floor_control()
