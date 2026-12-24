"""Test an eight-word checkpoint code with exact acceptance at the digit limits."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod
from random import Random

from flint import ctx, fmpz

import gfn_family_four_sign_match as matched
from gfn_family_four_sign_host import FIELDS, grid


FIXED = tuple(FIELDS[5:])
CHECKS = tuple(FIELDS[:2])
CODE = FIXED+CHECKS
V = prod(FIXED)
PRIME = 2**32-5
SCALE = 1 << 60
WEIGHTS = tuple((SCALE+q//2)//q for q in FIXED)
ERROR = sum(FIXED)//2
COFACTORS = tuple(V//q for q in FIXED)
INVERSES = tuple(pow(w, -1, q) for w, q in zip(COFACTORS, FIXED, strict=True))


def encode(digit):
    return tuple(digit % q for q in CODE)


def decode(words, cap, threshold):
    """Use the fast test unless the fixed-point interval straddles the limit."""
    if any(x < 0 or x >= q for x, q in zip(words, CODE, strict=True)):
        return False, "noncanonical"
    terms = [x*m % q for x, m, q in zip(words[:6], INVERSES, FIXED, strict=True)]
    value = sum(t*w for t, w in zip(terms, WEIGHTS, strict=True))
    level = (value+SCALE//2)//SCALE
    gap = abs(value-level*SCALE)-threshold
    if gap > ERROR:
        return False, "outside"
    exact = gap > -ERROR
    if exact:
        digit = sum(t*w for t, w in zip(terms, COFACTORS, strict=True))-level*V
        if abs(digit) > cap:
            return False, "exact outside"
    for q, stored in zip(CHECKS, words[6:], strict=True):
        check = sum(t*(w % q) for t, w in zip(terms, COFACTORS, strict=True))
        if (check-level*(V % q)) % q != stored:
            return False, "mismatch"
    return True, "exact inside" if exact else "inside"


def independent(words, cap):
    """Merge the eight congruences successively in the opposite order."""
    digit, scale = 0, 1
    for position in reversed(range(8)):
        q, x = CODE[position], words[position]
        if not 0 <= x < q:
            return False
        digit += scale*((x-digit)*pow(scale, -1, q) % q)
        scale *= q
    return min(digit, scale-digit) <= cap


def exercise(cap, rng, tally):
    assert 2*cap+1 > 2**128 and 1024*cap < V
    # For these six cases the capacity floor with 32-bit words is attainable.
    width = 5 if 2*cap+1 <= 2**160 else 6
    assert 2*cap+1 <= PRIME**width
    tally[f"independent width {width+2}"] += 1
    for digit in (-cap, 0, cap):
        data = tuple((digit+cap)//PRIME**i % PRIME for i in range(width))
        assert valid_block(data+syndromes(data))
        assert sum(d*PRIME**i for i, d in enumerate(data))-cap == digit
    assert min(prod(group) for group in combinations(CODE, 6)) > 2*cap
    threshold = cap*SCALE//V
    for sign in (-1, 1):
        for delta in (-2, -1, 0, 1, 2):
            digit = sign*(cap+delta)
            words = encode(digit)
            passed, route = decode(words, cap, threshold)
            assert passed == independent(words, cap) == (delta <= 0)
            assert route.startswith("exact")
            tally[route] += 1

    for _ in range(2048):
        digit = rng.randint(-cap, cap)
        inside = encode(digit)
        high = encode(rng.randint(cap+1, V//2))
        random_words = tuple(rng.randrange(q) for q in CODE)
        for words in (inside, high, random_words):
            passed, route = decode(words, cap, threshold)
            assert passed == independent(words, cap)
            tally[route] += 1
        assert decode(inside, cap, threshold)[0] and not decode(high, cap, threshold)[0]
    for width in (1, 2):
        for changed in combinations(range(8), width):
            for digit in (0, cap, -cap):
                broken = list(encode(digit))
                for j in changed:
                    broken[j] = (broken[j]+rng.randrange(1, CODE[j])) % CODE[j]
                assert not independent(broken, cap) and not decode(broken, cap, threshold)[0]
                tally["changed"] += 1
    for j, q in enumerate(CODE):
        broken = list(encode(0))
        broken[j] = q
        assert not decode(broken, cap, threshold)[0]
        tally["noncanonical"] += 1

    # Replacing two words suffices to change 0 into another valid digit in seven planes.
    other = prod(FIXED[:5])
    assert 0 < other <= cap
    assert sum(x != 0 for x in encode(other)[:7]) == 2
    assert sum(x != 0 for x in encode(other)) == 3


def syndromes(data):
    """Two check words for an ordered block of fewer than PRIME payload words."""
    first = second = 0
    for x in data:
        first += x
        second += first
    return first % PRIME, second % PRIME


def valid_block(code):
    return (2 < len(code) < PRIME+2 and all(0 <= x < PRIME for x in code)
            and code[-2:] == syndromes(code[:-2]))


def block_checks():
    rng = Random(2026122373)
    tests = 0
    for length in (5, 6, 24, 96):
        data = tuple(rng.randrange(PRIME) for _ in range(length))
        word = data+syndromes(data)
        assert valid_block(word)
        assert not valid_block((PRIME,)+word[1:])
        assert word[-1] == sum(x*(length-i) for i, x in enumerate(data)) % PRIME
        for width in (1, 2):
            for locations in combinations(range(length+2), width):
                damaged = list(word)
                delta = rng.randrange(1, PRIME)
                for i, j in enumerate(locations):
                    damaged[j] = (damaged[j]+(-delta if i else delta)) % PRIME
                assert not valid_block(tuple(damaged))
                tests += 1
    size = 6*2**21
    assert size < PRIME and all(q < PRIME for q in FIXED)
    assert (1_104_000_000*512*513)//2 < 2**63
    print("Block damage controls, target words and bytes", tests, size+2, 4*(size+2))


def price():
    fees = []
    for blocks in (316, 317):
        for shift in (1, 2, 3, 4, 5, 9):
            mixed = blocks-2*shift+1
            draws = 662*mixed+683*(317-mixed)+278*(blocks-316)
            fees.append(draws+blocks+1)
    for calls in (min(fees), max(fees)):
        years = Fraction("12.853344")*calls*1_582_313/31_557_600_000
        print("Publications, free primary years, share %", calls,
              f"{float(years):.6f}", f"{float(100*years/Fraction('93490.705158')):.6f}")


def main():
    ctx.prec = 160
    assert fmpz(PRIME).is_prime()
    block_checks()
    assert len(set(CODE)) == 8 and all(q < 1_104_000_000 for q in CODE)
    assert max(WEIGHTS) < 2**31 and sum(FIXED) == 2*ERROR
    assert sum(w*(q-1) for w, q in zip(WEIGHTS, FIXED, strict=True))+SCALE//2 < 2**63
    assert 6*1_104_000_000**2+6*1_104_000_000 < 2**63
    print("Normalized error bound", ERROR/SCALE)
    rows = matched.inputs(False).splitlines()[2:]
    rng = Random(2026122372)
    tally = Counter()
    for line in rows:
        x, y, _, _, z = map(int, line.split())
        a, b = grid.eighth(x, y)
        exercise(a+2*b+2, rng, tally)
        exercise(4*z**4+2, rng, tally)
    print("Two-word change in seven planes", prod(FIXED[:5]))
    print("Cases", sorted(tally.items()))
    price()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all checks")
    main()
