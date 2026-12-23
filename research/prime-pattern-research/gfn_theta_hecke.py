"""Hecke actions on the filtered Lambert basis and direct odd-square controls."""

from collections import Counter
from heapq import heappop, heappush
from itertools import combinations
from math import isqrt, prod

from gfn_theta_join import odd_squares
from gfn_theta_scalar import block, packed
from gfn_theta_walk import multiply


def terms(word):
    while word:
        low = word & -word
        yield low.bit_length()-1
        word ^= low


def section(word, step, end):
    kept = word & ((1 << (end*step+1))-1)
    digits = kept.to_bytes((end*step+8)//8, "little")
    return packed([(digits[i//8] >> (i % 8)) & 1 for i in range(0, end*step+1, step)])


def stretch(word, step, end):
    return sum(1 << (i*step) for i in terms(word) if i*step <= end)


def signed_residue(n, period):
    return min(n % period, -n % period)


def lambert(i, n, end):
    a = 1 << i
    m = signed_residue(n, 4*a)
    series = bytearray(end+1)
    series[0] = int(m > a)
    for d in (abs(a-m), 2*a-abs(a-m)):
        for divisor in range(d, end+1, 2*a):
            for j in range(divisor, end+1, divisor):
                series[j] ^= 1
    value = packed(series)
    current = packed(block(a, signed_residue(n, 2*a), end))
    child = packed(block(2*a, m, end))
    assert multiply(current, stretch(1 ^ value, 2, end), (1 << (end+1))-1) == child
    return value


def series(basis, n, end):
    delta = odd_squares(1, end)
    mask = (1 << (end+1))-1
    highest = max(j for p, j in basis)
    levels = [lambert(i, n, end) for i in range(1, highest.bit_length()+1)]
    powers = [1]
    for j in range(1, highest+1):
        bit = j & -j
        powers.append(multiply(powers[j-bit], levels[bit.bit_length()-1], mask))
    result = []
    for p, j in basis:
        powers[j] = multiply(powers[j], delta, mask)
        result.append(powers[j])
    return result


def combine(columns, word):
    result = 0
    for index in terms(word):
        result ^= columns[index]
    return result


def solver(columns, prefix):
    pivots = {}
    mask = (1 << (prefix+1))-1

    def reduce(value, label=0):
        while value:
            bit = value & -value
            if bit not in pivots:
                break
            row, index = pivots[bit]
            value ^= row
            label ^= index
        return value, label

    for i, column in enumerate(columns):
        value, label = reduce(column & mask, 1 << i)
        assert value
        pivots[value & -value] = value, label

    def fit(value):
        remainder, label = reduce(value & mask)
        assert not remainder
        assert combine(columns, label) == value
        return label

    return fit


def operators():
    bound, end = 12, 1024
    basis = [(p, j) for p in range(1, bound+1) for j in range(bound-p+1)]
    long = series(basis, 1, 11*end)
    columns = [x & ((1 << (end+1))-1) for x in long]
    fit = solver(columns, 256)
    counts = Counter()
    generator = [fit(x) for x in series(basis, 3, end)]
    for ell in (3, 5, 7, 11):
        image = series(basis, pow(ell, -1, 64), end)
        diamond = [fit(x) for x in image]
        hecke = []
        for i, (p, j) in enumerate(basis):
            first = section(long[i], ell, end)
            result = first ^ stretch(image[i], ell, end)
            action = fit(result)
            hecke.append(action)
            wrong = first ^ stretch(columns[i], ell, end)
            counts["untwisted errors"] += (result ^ wrong).bit_count()
            counts["Hecke columns"] += 1
            for k in terms(action):
                q, t = basis[k]
                assert q+t < p+j and 2*q+t <= 2*p+j and t <= j
            difference = action ^ diamond[i] ^ (1 << i)
            for k in terms(difference):
                q, t = basis[k]
                if q+t > p+j-2:
                    counts["first-order mismatches"] += 1
                    if counts["first-order mismatches"] == 1:
                        print("First-order control", ell, (p, j), (q, t))
        for i, (p, j) in enumerate(basis):
            assert combine(generator, hecke[i]) == combine(hecke, generator[i])
            assert combine(diamond, hecke[i]) == combine(hecke, diamond[i])
            drop = combine(hecke, hecke[i]) ^ diamond[i] ^ (1 << i)
            high = [basis[k] for k in terms(drop) if sum(basis[k]) >= p+j-1]
            assert high == ([(p, j-1)] if j and ell != 7 else [])
            counts["square columns"] += 1
        check_powered_actions(ell, basis, diamond, hecke, counts)
    assert counts["untwisted errors"] and not counts["first-order mismatches"]
    print("Actions", dict(counts))


def check_powered_actions(ell, basis, diamond, hecke, counts):
    identity = [1 << i for i in range(len(basis))]
    earlier, current = identity, hecke
    for exponent in range(2, 33):
        following = [combine(hecke, a) ^ combine(diamond, b)
                     for a, b in zip(current, earlier)]
        earlier, current = current, following
        power = 2
        while exponent % power == 0:
            drop = power-1
            leading = ell != 7 and (exponent//power) % 2 == 1
            for i, (p, j) in enumerate(basis):
                high = [basis[k] for k in terms(current[i] ^ identity[i])
                        if sum(basis[k]) >= p+j-drop]
                expected = [(p, j-drop)] if j >= drop and leading else []
                assert high == expected
                counts["powered columns"] += 1
            power *= 2


def witness(r, s, primes):
    # Count divisors directly at each exact coefficient.
    divisor_period = 2 << r
    targets = []
    for size in range(len(primes)+1):
        for selected in combinations(primes, size):
            n = prod(selected)**2 << s
            parity = 0
            for x in range(1, isqrt(n)+1, 2):
                t = n-x*x
                for d in range(1, isqrt(t)+1, 2):
                    if t % d:
                        continue
                    parity ^= signed_residue(d, divisor_period) == (1 << r)-1
                    if d*d != t:
                        parity ^= signed_residue(t//d, divisor_period) == (1 << r)-1
            targets.append(parity)
    return sum(targets) % 2, len(targets)


def squares():
    counts = Counter()
    for r in range(2, 5):
        m = 1 << (r-1)
        for j in range(min(4, m)):
            s = m-j
            actual, cells = witness(r, s, (3, 5, 11)[:j])
            assert actual
            counts["families"] += 1
            counts["direct cells"] += cells
            if j:
                control, _ = witness(r, s, (7, 5, 11)[:j])
                counts["wrong primes"] += not control
    assert counts["wrong primes"]
    print("Subset squares", dict(counts))


def powered_squares():
    tested = 0
    for r, s, factors in ((3, 1, (3**2,)), (4, 1, (3**4,)), (4, 2, (3**2, 5**2))):
        actual, cells = witness(r, s, factors)
        assert actual
        tested += cells
    assert not witness(3, 1, (7**2,))[0]
    assert not witness(4, 2, (3**2, 3**2))[0]
    for count in range(1, 8):
        parts = [-8]
        while len(parts) < count and parts[0] <= -4:
            half = heappop(parts)//2
            heappush(parts, half)
            heappush(parts, half)
        assert sum(parts) == -8 and (len(parts) == count) == (count <= 4)
    print("Powered subset cells, negative controls, split counts", tested, 2, 7)
    for j in (32_966_563, 55_532_139):
        s = 2*(100_663_296-j)
        log_m = 2*j-3
        assert log_m >= s.bit_length()+22
        print("j, s, log2 m, log2 total exponent in full odd root", j, s, log_m, log_m-22)


def residue_controls():
    for r, s, roots, factors, modulus in ((3, 1, (1, 3, 5), (13**2,), 24),
                                         (4, 2, (1, 7), (3**2, 5**2), 8)):
        a = 1 << r
        largest = (max(roots)*prod(factors))**2 << s
        table = block(a, a-1, largest)
        for root in roots:
            bits = []
            for length in range(len(factors)+1):
                for chosen in combinations(factors, length):
                    d = root*prod(chosen)
                    assert (d-root) % modulus == 0
                    n = d*d << s
                    bits.append(sum(table[n-x*x] for x in range(1, isqrt(n)+1, 2)) % 2)
            assert sum(bits) % 2
            print("Residue r, s, D0, modulus and bits", r, s, root, modulus, bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    operators()
    squares()
    powered_squares()
    residue_controls()
