"""Independent small-radius checks of the additive signed strip."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod


def twice(x):
    shifted = x << 1
    return shifted ^ 0x11D if shifted >= 256 else shifted


@cache
def scale(value, exponent):
    for _ in range(15*(exponent % 17)):
        value = twice(value)
    return value


def tag(i):
    return scale(1, i % 17)


def points(label, d):
    count = 0
    for y in range(1, isqrt(label//d)+1, 2):
        rem = label-d*y*y
        x = isqrt(rem)
        if x % 2 and x*x == rem:
            count += 1
    return count


def cutoff(x, wheel, denominator):
    num = denominator-1
    exact = isqrt((num*(x-1))**2//(x*(denominator*wheel)**2))
    if num*num < x:
        assert exact == isqrt((x-2)*num*num//(denominator*wheel)**2)
    return exact


def labels(x, wheel, stats):
    last = isqrt((x-2)//(wheel*wheel))
    assert last == isqrt((x-1)**2//(x*wheel*wheel))
    flags = {}
    for y in range(1, last+1, 2):
        label = (x-1)**2-x*(wheel*y)**2
        assert label >= 1+5*x
        flags[y] = points(label, 8) % 2
        assert flags[y] == points(label, 16) % 2
        stats["positive labels"] += 1
    return last, flags


def rows(n, p, flags, bounds, stats):
    values = {}
    owners = {}
    for h in range(-(p//2), p//2+1):
        answer = 0
        for i in range(-n//2, n//2):
            y = (2*i+1)*p+2*h
            if i not in (-n//2, n//2-1):
                assert abs(y) <= min(bounds)
            if abs(y) not in flags:
                stats["clipped"] += 1
                continue
            assert y not in owners
            owners[y] = h
            if flags[abs(y)]:
                answer ^= tag(i)
        values[h] = answer
    assert set(owners) == set(flags) | {-y for y in flags}
    for y in flags:
        assert owners[y] == -owners[-y]
        assert (owners[y] == owners[-y]) == (owners[y] == 0)
        stats["self-opposite"] += owners[y] == 0
        stats["opposite pairs"] += 1
    for bound in bounds:
        assert sum(abs(y) <= bound for y in owners) == 2*sum(y <= bound for y in flags)
    stats["rows"] += p
    return values


def reduced_tape(p, flags):
    out = bytearray(p)
    for y, mark in flags.items():
        if mark:
            for signed in (y, -y):
                power = (signed-1)//2-(p-1)//2
                carry, residue = divmod(power, p)
                out[residue] ^= tag(carry)
    return out


def check_queries(n, p, flags, centered, stats):
    tape = reduced_tape(p, flags)
    for a, b in ((0, 0), (p-1, p-1), (p//2, 1), (p-1, 3 % p), (1, p//2)):
        for e in (0, 1, 7):
            words = []
            for v in range(4):
                shift = a+b*v
                raw = 0
                for i in range(-n//2-v-1, n//2):
                    y = (2*i+1)*p+2*shift
                    if flags.get(abs(y)):
                        raw ^= tag(i+e*v)
                wrap = (shift+p//2)//p
                word = centered[shift-wrap*p]
                old = scale(word, e*v)
                fixed = scale(word, e*v-wrap)
                carry, residue = divmod(shift, p)
                folded = scale(tape[residue], e*v-carry)
                assert raw == fixed == folded
                words.append((raw, old))
            for start in range(4):
                total = wrong = 0
                for raw, old in words[start:]:
                    total ^= raw
                    wrong ^= old
                    stats["queries"] += 1
                    stats["nonzero"] += bool(total)
                    stats["wrong unscaled"] += total != wrong
                    g = gcd(b, p)
                    stats["singular"] += (b//g-e*(p//g)) % 17 == 0


def joint_laws(periods, stats):
    for p in sorted(periods):
        for v, w in combinations(range(4), 2):
            law = Counter(((a+b*v) % p, (a+b*w) % p) for a in range(p) for b in range(p))
            g = gcd(w-v, p)
            assert len(law) == p*p//g and set(law.values()) == {g}
            stats["pair laws"] += 1
            stats["nonunits"] += g > 1


def production_constants():
    primes = [p for p in range(2, 128) if all(p % d for d in range(2, isqrt(p)+1))]
    modulus = prod(primes)
    assert modulus.bit_length() < 200
    assert 82_292_400+200-82_292_742 < -140
    assert 82_292_742-256-1 == 82_292_485
    assert 332_192_807*30_102_999_566_398 > 99_999_999*10**14
    print("Prime count, modulus bits", len(primes), modulus.bit_length())


def main():
    production_constants()
    assert len({tag(i) for i in range(17)}) == 17
    assert scale(tag(16), 1) == 1
    stats, periods = Counter(), set()
    for a in range(7, 16, 2):
        x = 2**a
        for wheel in (1, 7):
            last, flags = labels(x, wheel, stats)
            for n in (4, 8, 16):
                lower = last//n+1
                first = lower if lower % 2 else lower+1
                for p in (first, first+2):
                    if not 3 <= p <= 63 or (n-1)*p > last:
                        continue
                    assert last < n*p
                    stats["geometries"] += 1
                    if p <= 31:
                        periods.add(p)
                    bounds = [cutoff(x, wheel, d) for d in (2**27, 4*n)]
                    centered = rows(n, p, flags, bounds, stats)
                    check_queries(n, p, flags, centered, stats)
    joint_laws(periods, stats)
    assert all(stats[key] for key in ("wrong unscaled", "clipped", "singular", "nonunits"))
    print(dict(stats))


if __name__ == "__main__":
    main()
