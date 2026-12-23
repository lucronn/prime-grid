"""Check exact scalar recodings, sign permutations and lookahead cost bounds."""

from hashlib import sha256
from itertools import product
from math import gcd, prod

from flint import fmpz
import gmpy2 as mp

import gfn_recode as recode


def jacobi_test():
    total = 0
    for n in (17, 257, 1025, 53825):
        assert mp.jacobi(3, n) == -1
        units = [v for v in range(1, n) if gcd(v, n) == 1]
        for length in range(1, 10):
            patterns = set()
            for word in range(1 << length):
                states = [1]
                for k in range(length-1, 0, -1):
                    suffix = word % (1 << k)
                    states.append(units[(k*41+suffix**2+17*suffix) % len(units)])
                states.append(1)
                start = (0, 3, 5, 41)[word % 4]
                x = y = start
                signs = 0
                for i in range(length):
                    bit = word >> (length-1-i) & 1
                    multiplier = pow(states[i], -2, n)*states[i+1]*3**bit % n
                    x = x*x*3**bit % n
                    y = y*y*multiplier % n
                    assert y == x*states[i+1] % n
                    signs = 2*signs+int(mp.jacobi(multiplier, n) == -1)
                patterns.add(signs)
                assert y == pow(start, 1 << length, n)*pow(3, word, n) % n
                total += 1
            assert len(patterns) == 1 << length
    assert mp.jacobi(3, 13) == 1
    assert [mp.jacobi(3**d, 17) for d in (0, 1)] == [mp.jacobi(3**d, 17) for d in (0, 3)]
    print("Arbitrary modular paths", total)


def apply(word, starts):
    digits = list(word)
    for i in starts:
        assert digits[i:i+2] == ["1", "1"]
        digits[i:i+2] = "03"
    return "".join(digits)


def switches(word):
    return recode.stats(word)[0]-recode.stats(word)[2]


def disjoint(word, i=1):
    yield ()
    for j in range(i, len(word)-2):
        if word[j:j+2] == "11":
            for rest in disjoint(word, j+2):
                yield (j,)+rest


def substitution_test():
    assert 3**25 < 10**12
    assert ((3*((1 << 26)-1)+2+24)//25)*12 < 99_999_999
    assert {m for m in (1, 3, 27) if 3*m in (1, 3, 27)} == {1}
    checked = 0
    for length in range(1, 11):
        for digits in product("01", repeat=length):
            word = "".join(digits)
            bits = [int(b) for b in word]
            for starts in disjoint(word):
                recoded = apply(word, starts)
                assert recode.horner(recoded) == int(word, 2)
                assert recoded[0] == word[0] and recoded[-1] == word[-1]
                change = sum(2*bits[i-1]+bits[i+2]-(i+2 in starts) for i in starts)
                assert switches(recoded)-switches(word) == change >= 0
                assert word.count("1")-recode.stats(recoded)[2] == len(starts)
                checked += 1
    # A two-bit memory may replace the middle of 01010 by 013.
    assert recode.horner("00130") == int("01010", 2)
    assert switches("00130") < switches("01010")
    for b in product((0, 1), repeat=3):
        scale = [0, int(b == (1, 0, 1)), int(b == (1, 0, 1)), 0]
        corrected = [2*scale[i]+b[i]-scale[i+1] for i in range(3)]
        assert set(corrected) <= {0, 1, 3}
        assert corrected == ([0, 1, 3] if scale[1] else list(b))
    print("Protected disjoint-pair words", checked)


def uniform_test():
    # A table is indexed by the three bits after the required next one.
    legal = ties = 0
    for table in range(256):
        selected = {i+8 for i in range(8) if table >> i & 1}
        if any((2*x+y) % 16 in selected for x in selected for y in (0, 1)):
            continue
        legal += 1
        gap = 0
        for k in range(256):
            word = format(k, "08b")
            padded = word+"0000"
            starts = [i for i in range(1, 6)
                      if word[i] == "1" and int(padded[i+1:i+5], 2) in selected]
            gap += recode.stats(apply(word, starts))[0]-recode.stats(word)[0]
        assert gap >= 0
        ties += gap == 0
    assert 1 < ties < legal
    print("Legal four-bit tables, ties", legal, ties)


def full_tables():
    # Test the stationary modular constraints directly on the 16 units of Z/17.
    for h in (1, 2):
        count = 1 << h
        accepted = []
        for table in product(range(1, 17), repeat=count):
            for word in range(2*count):
                before, after = table[word//2], table[word % count]
                if 3**(word//count)*after*pow(before, -2, 17) % 17 not in (1, 3, 10):
                    break
            else:
                accepted.append(table)
        assert accepted == [(1,)*count]
    # Omit 01. The local constraints on 00, 10 and 11 alone allow this solution.
    table = [pow(3, -1, 17), 1]
    actual = [3**b*table[c]*pow(table[b], -2, 17) % 17 for b, c in product((0, 1), repeat=2)]
    assert actual == [3, 9, 1, 3]
    print("Complete modular tables", 16**2+16**4)


def cutoff(words):
    for h in range(1, 11):
        observed = {word[i:i+h+1] for word in words for i in range(1, len(word)-h-1)}
        if len(observed) < 1 << (h+1):
            return h-1
    return 10


def fresh(base, power):
    odd = base//(base & -base)
    divisor = prod(recode.carry.grid.component(int(p), 37) for p, _ in fmpz(odd).factor())
    width = recode.HEAD+4*recode.BLOCK
    lower = upper = odd
    for _ in range(power):
        lower, upper = lower**2, upper**2
        drop = max(0, upper.bit_length()-width-divisor.bit_length()-100)
        lower >>= drop
        upper = -(-upper >> drop)
    lower, upper = lower//divisor, -(-upper//divisor)
    drop = lower.bit_length()-width-1
    assert drop >= 0 and lower >> drop == upper >> drop
    prefix = bin(lower >> drop)[3:]
    if power == 10:
        exact, rem = divmod(odd**1024, divisor)
        assert not rem and bin(exact)[3:3+width] == prefix
    return prefix[:recode.HEAD], [prefix[i:i+recode.BLOCK] for i in range(recode.HEAD, width, recode.BLOCK)]


def possible_gain(words, horizon):
    counts = [0]*(1 << horizon)
    boundary = 0
    for word in words:
        for i in range(1, len(word)-2):
            if word[i:i+2] != "11":
                continue
            if i+horizon >= len(word):
                boundary += word[i-1] == "0"
                continue
            code = int(word[i+1:i+1+horizon], 2)
            counts[code] += 1 if word[i-1] == "0" else -1
    return boundary+sum(max(0, count) for count in counts)


def panel():
    known = ("e51f58f56a27da2cc56613f26f30cd6b8fe5723f0b9ed373ef91a63d40dafce7",
             "c7f87719bae644057a3555ddaac25e6a24e98d88bf2046d3204c04b0b23ca0b6")
    for family, digest in zip(recode.FAMILIES, known, strict=True):
        for base in family:
            fresh(base, 10)
        heads, sets = zip(*(fresh(base, 23) for base in family), strict=True)
        assert sha256("".join(heads).encode()).hexdigest() == digest
        words = [w for group in sets for w in group]
        print("Fresh mixed steps and digest", sum(map(len, words)), sha256("".join(words).encode()).hexdigest())
        print("Complete lookahead by endpoint", [cutoff(group) for group in sets])
        fixed = []
        for word in words:
            starts = [i for i in range(1, len(word)-2) if word[i:i+3] == "110"]
            target = apply(word, starts)
            assert recode.horner(target) == int(word, 2)
            fixed.append(target)
        baseline = sum(recode.stats(w)[0] for w in words)
        for name, chosen in (("binary", words), ("last pair", fixed)):
            score, _, active = map(sum, zip(*(recode.stats(w) for w in chosen), strict=True))
            print(name, "cost, active, switches", score, active, score-active)
        for horizon in (2, 4, 8, 10):
            gain = sum(possible_gain(group, horizon) for group in sets)
            assert baseline-score <= gain
            print("Horizon, upper saving, percent", horizon, gain, round(100*gain/baseline, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the modular and accounting checks")
    jacobi_test()
    substitution_test()
    uniform_test()
    full_tables()
    panel()
