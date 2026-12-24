"""Reproduce the decimal windows from the public Pell coordinates and divisors."""

import argparse
from base64 import b64decode
from pathlib import Path
from struct import iter_unpack
import json

from flint import arb, ctx
from gmpy2 import mpz


M = 1 << 22
L = 3 * M
Q = 167_772_161
ALL = (1 << 18) - 1


def examples():
    path = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js")
    data = json.loads(path.read_text().removeprefix("const sieveData = ").rstrip(";\n"))
    words = b64decode(data["words"])
    groups = {}
    eligible = []
    scaled = index = 0
    for a, b, first, count in iter_unpack("<4H", b64decode(data["groups"])):
        for delta in range(count):
            index += 1
            scale = first + delta * (1 + a % 2)
            if scale % 1000 and index not in (102170, 103694):
                continue
            mask = int.from_bytes(words[3*index-3:3*index], "little")
            groups[index] = (scale*a, scale*b, mask & ALL)
            if scale % 1000 == 0:
                scaled += 1
                if (mask >> 8) & 3 in (1, 2):
                    hit = data["patterns"][mask >> 18] & (3 << 8)
                    eligible.append((not hit, index))
    chosen = min(eligible)[1]
    counts = index, scaled, len(eligible), sum(not other for other, _ in eligible)
    assert counts == (311037, 625, 286, 84) and chosen == 23458
    print("Panel, scaled, opposite outcomes, first divisor", counts)
    primes = [q for q, _ in data["primes"]]
    assert len(set(primes)) == len(primes) == 628
    for group in (chosen, 102170, 103694):
        x, y, live = groups[group]
        a, b = 17*x-24*y, 17*y-12*x
        hits = []
        for j in range(-4, 5):
            factors = [[], []]
            for q in primes:
                u, v = a, b
                for _ in range(22):
                    u, v = (u*u+2*v*v) % q, 2*u*v % q
                for i, sign in enumerate((-1, 1)):
                    real = u*u + 2*v*v + 2*sign*v + 1
                    radical = 2*u*v + sign*u
                    if (real*real - 2*radical*radical) % q == 0:
                        factors[i].append(q)
            hits.extend(factors)
            a, b = a+2*b, a+b
        assert sum(1 << i for i, row in enumerate(hits) if not row) == live
        print(group, x, y, "shift zero", hits[8:10], "open", live.bit_count())
        if group == chosen:
            assert hits[8:10] == [[], [Q, 116031225857]]
    return groups[chosen][:2], [groups[i][:2] for i in (102170, 103694)]


def floor(value):
    integer = value.floor().unique_fmpz()
    if integer is None:
        raise ArithmeticError("Interval crosses an integer")
    return int(integer)


def prefix(rows, shifts, minimum):
    # Enclose each small signed difference from the common integer H^(2m).
    heights = {abs(x*x - 2*y*y) for x, y in rows}
    assert len(heights) == 1
    height = heights.pop()
    root = arb(2).sqrt()
    k = arb(height)**M
    d = floor(2*k.log()/arb(10).log()) + 1
    differences = []
    for x, y in rows:
        for j in shifts:
            u = ((x + y*root)*(1+root)**j)**M
            v = ((x - y*root)*(1-root)**j)**M
            radical = (u-v)/(2*root)
            for sign in (-1, 1):
                differences.append(1 + 8*radical**2 + 4*sign*radical*(1-k))
    # Keep 40 places past the order of the largest difference, then discard
    # four guard places. Only a single carry from the two fractions is possible.
    largest = max(abs(value) for value in differences)
    cut = floor(largest.log()/arb(10).log()) - 40
    unit = arb(10)**cut
    offsets = [floor(x/unit) for x in differences]
    reduced, exponent = height, cut
    while reduced % 10 == 0:
        reduced //= 10
        exponent -= 2*M
    center = mpz(reduced)**(2*M) // (mpz(10)**exponent)
    guard = 10000
    for offset in set(offsets):
        assert (center + offset) % guard != guard-1
    low = (center + min(offsets)) // guard
    high = (center + max(offsets)) // guard
    places = len(str(int(high-low)))
    while low // (10**places) != high // (10**places):
        places += 1
    shared = d - cut - 4 - places
    assert shared >= minimum
    first = str(low // (mpz(10)**(d-cut-4-18)))
    assert len(first) == 18
    print("Height, candidates, digits, equal prefix", height, len(differences), d, shared)
    print("First 18", first, "cut", cut, "offsets", min(offsets), max(offsets))
    for name, value in (("low", low), ("high", high)):
        window = value // 10**(places-12) % 10**24
        print(name, "12 shared, 12 from first difference", f"{int(window):024d}")
    return d, shared


def mirror(x, y):
    assert x % 1000 == y % 1000 == 0
    a, b = mpz(x//1000), mpz(y//1000)
    for _ in range(22):
        a, b = a*a + 2*b*b, 2*a*b
    magnitude = 4*b
    assert 0 < magnitude < mpz(10)**L and magnitude % 10 == 8
    length = magnitude.num_digits(10)
    if magnitude < mpz(10)**(length-1):
        length -= 1
    square_tail = 8*(b % 10**12)**2 % 10**12
    assert length == 12461621 and square_tail % 10 == 2
    print("Equal suffix, nines, initial nines/zeros", L, L-1, L-length)
    # In columns L through 2L-1 the minus sign borrows once from column 2L.
    for sign in (-1, 1):
        block = mpz(10)**L - magnitude if sign < 0 else magnitude
        print(sign, "above block", f"{int(square_tail - (sign < 0)):012d}",
              "after run", f"{int(block // mpz(10)**(length-24) % 10**24):024d}",
              "block end", f"{int(block % 10**24):024d}")


def verify_extremes(x, y, digits, shared, expected):
    # Independent exact integers. Recover the radical coefficient via the
    # trace doubling law, then evaluate the norm as a sum of two squares.
    norm = mpz(x*x-2*y*y)
    trace, radical = mpz(2*x), mpz(y)
    for _ in range(22):
        radical *= trace
        trace = trace*trace - 2*norm
        norm *= norm
    assert radical > 0
    cut = mpz(10)**(digits-shared-12)
    for sign, window in zip((1, -1), expected):
        value = (norm - 2*sign*radical)**2 + (2*radical + sign)**2
        head = value // cut
        del value
        assert head % 10**24 == window
        if sign == 1:
            common = head // 10**12
        else:
            assert head // 10**12 == common
    assert expected[0] // 10**11 != expected[1] // 10**11
    print("Exact integer comparison", digits, shared, "passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true", help="Form the four extreme integers explicitly")
    args = parser.parse_args()
    ctx.prec = 384
    pair, stripes = examples()
    mirror(*pair)
    center = prefix([pair], [0], 24000000)
    both = prefix(stripes, range(-4, 5), 18000000)
    if args.verify:
        verify_extremes(*pair, *center, (515912454008470502236467, 515912454008841448037229))
        a, b = stripes[1]
        verify_extremes(17*a+24*b, 12*a+17*b, *both,
                        (253837446287692010592110, 253837446287701203035455))
