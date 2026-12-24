"""Prove the mirror boundaries for all scaled sign pairs in the public Pell panel."""

from base64 import b64decode
from collections import Counter
import json
from math import gcd
from pathlib import Path
from struct import iter_unpack


def boundaries(x, y):
    # Coordinates after dividing the base by 1,000. Compare repeated squaring
    # against the conjugate trace recurrence over a different modulus.
    a, b = x, y
    trace, norm, radical = 2*x, x*x-2*y*y, y
    for _ in range(22):
        a, b = (a*a+2*b*b) % 10**12, 2*a*b % 10**12
        radical = trace*radical % 10**16
        trace, norm = (trace*trace-2*norm) % 10**16, norm*norm % 10**16
    assert b != 0 and b == radical % 10**12
    extra = 0
    while b % 10 == 0:
        extra += 1
        b //= 10
    assert (8*b) % 10 and (16*b*b) % 10
    # Independent closed form. The two coordinates are never both zero mod 5.
    assert x*y and (x % 5 or y % 5)
    assert max(abs(x), abs(y)) < 40000
    assert extra == sum(x*y % 5**i == 0 for i in range(1, 8))
    if extra == 0:
        assert 8*radical*radical % 10 == 2
    return extra


def census():
    path = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js")
    data = json.loads(path.read_text().removeprefix("const sieveData = ").rstrip(";\n"))
    words = b64decode(data["words"])
    index = 0
    counts, outcomes, phases = Counter(), Counter(), Counter()
    matched = Counter()
    for a, b, first, length in iter_unpack("<4H", b64decode(data["groups"])):
        for step in range(length):
            index += 1
            s = first + step*(1+a%2)
            if s % 1000:
                continue
            mask = int.from_bytes(words[3*index-3:3*index], "little")
            x, y = a*(s//1000), b*(s//1000)
            x, y = 17*x-24*y, 17*y-12*x
            extensions = []
            for column in range(9):
                extra = boundaries(x, y)
                extensions.append(extra)
                counts[extra] += 1
                outcome = (mask >> (2*column)) & 3
                outcomes[outcome] += 1
                # This integer test for |x| + |y|sqrt(2) < 1000 bounds
                # the unscaled radical. The proof appears in the digit notes.
                if extra == 0 and abs(x) < 1000 and (1000-abs(x))**2 > 2*y*y:
                    assert column == 4 and x > 0 and y > 0
                    assert (x*x-2*y*y) % 5 != 0
                    matched[outcome] += 1
                x, y = x+2*y, x+y
            lit = [i for i, e in enumerate(extensions) if e]
            assert lit == [lit[0], lit[0]+3, lit[0]+6]
            phases[lit[0]-4] += 1
            if index == 23458 or max(extensions) == 5:
                print("Group", index, extensions)
    assert index == 311037 and counts.total() == outcomes.total() == 5625
    assert matched == {0: 31, 1: 46, 2: 46, 3: 79}
    print("Equal runs flanking 1 over 2, by open signs", sorted(matched.items()))
    print("Extra tail places", sorted(counts.items()))
    print("Open signs (minus=1, plus=2)", sorted(outcomes.items()))
    print("First extended shift", sorted(phases.items()))
    print("Columns summing to nine", sum((3*2**22+e-1)*n for e, n in counts.items()))


def valuation(n, prime):
    assert n
    exponent = 0
    while n % prime == 0:
        n //= prime
        exponent += 1
    return exponent


def carry_window(x, y):
    """Read both the carry and the fixed 24-place window above offset 24."""
    a, b = x*x+2*y*y, 2*x*y
    tens = 0
    while a % 10 == b % 10 == 0:
        a, b = a//10, b//10
        tens += 1
    modulus = 10**52
    for _ in range(21):
        a, b = (a*a+2*b*b) % modulus, 2*a*b % modulus
    residue = 4*b % modulus
    assert residue
    fixed = residue // 10**24 % 10**24
    extra = 0
    while residue % 10 == 0:
        extra += 1
        residue //= 10
    assert extra+12 <= 52
    return tens*2**21+extra, -residue % 10**12, residue % 10**12, fixed


def check_steps(steps, twins):
    """Compare decimal squaring with the unit power reduced modulo 2**46."""
    # Write (1 + sqrt(2))**(2**22) = a + b*sqrt(2).
    a, b = 1, 1
    for _ in range(22):
        a, b = (a*a+2*b*b) % 2**46, (2*a*b) % 2**46
    assert valuation(a-1, 2) == 44 and valuation(b, 2) == 22
    assert sum(steps.values()) == 197104
    for parity, groups in ((0, 22290), (1, 2348)):
        # Reconstruct the step, zero modulo 5**24, from its binary residue.
        gap = (1+parity)*2**21
        binary = (b >> 22)*pow(5, gap-24, 2**24)
        step = (binary*pow(5**24, -1, 2**24) % 2**24)*5**24
        assert steps[parity, step] == groups*8
        assert step % 10**23 == 30_960_071_086_883_544_921_875
        assert gcd(step, 10**23) == 5**23
    assert len(steps) == 2
    print("Initial parity and 24-digit increments", sorted(steps.items()))

    first, second = twins[697], twins[41392]
    assert len(first) == len(second) == 9
    for x, y in zip(first, second, strict=True):
        assert (y-x) % 10**23 == 26_757_812_500_000_000_000_000
        assert valuation(y-x, 10) == 14
        assert x % 10**23 and y % 10**23
    print("Shared tail at all 18 positions", 5*2**21+24+14)


def all_carries():
    path = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js")
    data = json.loads(path.read_text().removeprefix("const sieveData = ").rstrip(";\n"))
    words = b64decode(data["words"])
    index = total = equal = 0
    starts, outcomes = Counter(), Counter()
    counts = {2: Counter(), 5: Counter()}
    longest = {2: (0, []), 5: (0, [])}
    steps = Counter()
    twins = {}
    for a, b, first, length in iter_unpack("<4H", b64decode(data["groups"])):
        assert gcd(a, b) == 1
        for step in range(length):
            index += 1
            s = first + step*(1+a%2)
            if s % 5:
                continue
            mask = int.from_bytes(words[3*index-3:3*index], "little")
            two = valuation(s, 2)*2**22 + (a % 2 == 0)*2**21
            five = valuation(s, 5)*2**22
            assert min(two, five) >= 2**21
            limit = 2 if two < five else 5
            x, y = 17*a-24*b, 17*b-12*a
            extensions = []
            windows = []
            for shift in range(-4, 5):
                u, v = (x, y) if x % 2 else (y, x//2)
                assert u % 2 and max(abs(u), abs(v)) < 40000
                left = two+24+valuation(v, 2)
                right = five+valuation(u*v, 5)
                c, minus, plus, fixed = carry_window(s*x, s*y)
                if limit == 2:
                    windows.append(fixed)
                assert c == min(left, right) and minus+plus == 10**12
                assert (minus % 10 == plus % 10) == (limit == 2) == (left < right)
                assert min(left+1, right) == c+(limit == 2)
                e = c-(two+24 if limit == 2 else five)
                extensions.append(e)
                counts[limit][e] += 1
                starts[minus % 10, plus % 10] += 1
                outcomes[((mask >> (2*(shift+4))) & 3).bit_count()] += 1
                total += c-1
                equal += c+(limit == 2)
                if c > longest[limit][0]:
                    longest[limit] = (c, [])
                if c == longest[limit][0]:
                    longest[limit][1].append((index, shift))
                if index in (697, 41392, 104786, 94887, 23458) and shift in (-4, -2, 0, 4):
                    print("Boundary", index, shift, c, f"{minus:012d}", f"{plus:012d}")
                x, y = x+2*y, x+y
            if windows:
                assert len(windows) == 9
                steps.update((a % 2, (end-start) % 10**24)
                             for start, end in zip(windows, windows[1:]))
                if index in (697, 41392):
                    assert two == 5*2**21 and five == 8*2**21
                    twins[index] = windows
            for level in range(1, max(extensions)+1):
                period = 2**level if limit == 2 else 3*5**(level-1)
                active = [i for i, e in enumerate(extensions) if e >= level]
                assert active == list(range(active[0] % period, 9, period))
            assert max(extensions) >= (3 if limit == 2 else 1)
    assert index == 311037 and starts.total() == 560988
    assert total == 2201964392737 and equal == 2201965175467
    assert starts[5, 5] == 221742 and outcomes == {0: 57570, 1: 249332, 2: 254086}
    check_steps(steps, twins)
    mask_a, mask_b = [int.from_bytes(words[3*i-3:3*i], "little") & (2**18-1)
                      for i in (697, 41392)]
    assert (mask_a ^ mask_b).bit_count() == 7
    assert (mask_a >> 2) & 3 == 1 and (mask_b >> 2) & 3 == 2
    for p in (2, 5):
        print("Limiting prime, pairs, extensions, longest C and groups",
              p, counts[p].total(), sorted(counts[p].items()), longest[p])
    print("Carry pairs, open signs", sorted(starts.items()), sorted(outcomes.items()))
    print("Mirrored columns, matching digits", total, equal)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    census()
    all_carries()
