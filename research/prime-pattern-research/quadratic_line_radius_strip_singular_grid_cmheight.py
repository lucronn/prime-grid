"""Finite checks on repeated height digits in the restricted five-witness parity."""

from collections import Counter
from math import gcd, isqrt, lcm

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmsection import mark
from quadratic_line_radius_strip_singular_grid_quartet_check import is_prime, primes


def label(r, z, s):
    return (8 << (2*(s+r)))-(1+(4*z << s))**2


def witness(number, small):
    """Identify one prime at seven modulo eight with odd valuation on a toy label."""
    residual = number
    for p in small:
        if p*p > residual:
            break
        if residual % p:
            continue
        exponent = 0
        while residual % p == 0:
            residual //= p
            exponent += 1
        if p % 8 == 7 and exponent % 2:
            return p, exponent
    assert residual % 8 == 7 and is_prime(residual)
    return residual, 1


def sign_counts(k):
    counts = Counter()
    stack = [(k, START)]
    while stack:
        remaining, node = stack.pop()
        if not remaining:
            counts[node[2]] += 1
        else:
            stack.extend((remaining-1, step(node, sign)) for sign in (-1, 1))
    return counts


def inspect_height(r, s, counts, small, stats, seeds):
    top = isqrt(4**r//2)
    exact = Counter()
    paths = Counter()
    for z in range(-top, top+1):
        x = 1+(4*z << s)
        number = label(r, z, s)
        if number <= 0:
            continue
        p, exponent = witness(number, small)
        period = p**exponent*((p-1)//2)
        assert period % 2 and pow(2, period, p**(exponent+1)) == 1
        if s == 3:
            seeds.append((r, z, p, exponent))
        bit = mark(number)
        assert not bit or (number == p*isqrt(number//p)**2 and exponent % 4 == 1)
        selected = number % 5 in (2, 3)
        expected = bit and selected
        assert expected == counts[x] % 2
        stats["labels"] += 1
        stats["selected"] += selected
        stats["primes"] += selected and is_prime(number)
        stats["composite marks"] += expected and not is_prime(number)
        for width in (2, 4, 8):
            exact[width, z % width] ^= expected
            paths[width, z % width] ^= counts[x] % 2
    for width in (2, 4, 8):
        for a in range(width):
            exact.setdefault((width, a), 0)
            assert paths[width, a] == exact[width, a]
            stats["bins"] += 1
            stats["odd bins"] += paths[width, a]
    return exact


def pump(seeds):
    # Force the two inserted blocks of the word 1 0^j 1 1^j to act identically.
    common = 1
    for _, _, p, exponent in seeds:
        odd = (p-1)//2
        phi = sum(gcd(i, odd) == 1 for i in range(1, odd+1))
        common = lcm(common, phi, (p-1)*p**(exponent-1))
    for r, z, p, exponent in seeds:
        modulus = p**(exponent+1)
        period = (p-1)//2*p**exponent
        for repeat in (common, 2*common, 7*common):
            s = (pow(2, 2*repeat+1, period)+pow(2, repeat+1, period)-1) % period
            assert s == 3 % period
            t = pow(2, s, modulus)
            value = (8*4**r*t*t-(1+4*z*t)**2) % modulus
            assert value == label(r, z, 3) % modulus and value != 0
    print("Pumped seed labels, period bits, modular checks", len(seeds),
          common.bit_length(), 3*len(seeds))


def elementary_check():
    stats = Counter()
    for r in range(3):
        top = isqrt(4**r//2)
        for z in range(-top, top+1):
            for s in range(1, 5):
                seed = label(r, z, s)
                if seed <= 0:
                    continue
                a = 8*(4**r-2*z*z)
                b = -8*z
                if 16*a*4**s < 9*seed or 4*b*b > a*seed:
                    continue
                if 32*4**r >= a*seed:
                    continue
                period = None
                power = 1
                for candidate in range(1, (49990-2*(r+s))//6):
                    power = (2*power) % (seed**2)
                    if power == 1:
                        period = candidate
                        break
                if period is None:
                    continue
                squares = 0
                for i in (1, 2, 3):
                    total = label(r, z, s+i*period)
                    assert total.bit_length() < 50000
                    quotient, remainder = divmod(total, seed)
                    assert not remainder and quotient % seed == 1
                    squares += isqrt(quotient)**2 == quotient
                    stats["quotients"] += 1
                assert squares < 3
                stats["triples"] += 1
                stats["squares"] += squares
    assert stats["triples"]
    print("Concavity checks", dict(stats))


if __name__ == "__main__":
    small = list(primes(isqrt(8 << 32)))
    seeds = []
    rows = {}
    windows = [Counter(), Counter()]
    for k in range(3, 17):
        counts = sign_counts(k)
        for r in (2, 3, 4):
            s = k-r
            if 1 <= s <= 12:
                stats = windows[int(s > 7)]
                row = inspect_height(r, s, counts, small, stats, seeds)
                for shift in (3, 6):
                    if s <= shift:
                        continue
                    previous = rows[r, s-shift]
                    for key, value in row.items():
                        stats[f"shift {shift} tests"] += 1
                        stats[f"shift {shift} misses"] += previous[key] != value
                rows[r, s] = row
    for window in windows:
        print("Height window", dict(window))
    pump(seeds)
    elementary_check()
