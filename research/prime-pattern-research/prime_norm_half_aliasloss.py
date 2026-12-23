"""Concealing the highest anchor bit in each row of the fixed progression."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import factorial
from operator import xor

from flint import fmpz

from prime_norm_half_aliasweights import rank
from prime_norm_half_jump import positive
from prime_norm_half_rounds import EXTRA, K_BITS, L, PAIR, U, V
from theta_decode import Field


TWIN = F("7.15e-13")


def large_sieve():
    k = K_BITS-400
    shift = F(k+459, 25*(2**25-1))
    assert shift < F(".2")
    assert sum(shift**j/factorial(j) for j in range(8))+2*shift**8/factorial(8) < F("1.23")
    assert K_BITS-128-2*83_048_000 >= 690
    assert 2*31**2*F("1.23")*(1+F(1, 2**690))/(83_048_000*F(".69314"))**2 < TWIN


def bounds():
    w = 2*V
    bmin = 2*U-2*PAIR-L*TWIN
    fmax = 16*PAIR+4*L*TWIN
    twins = 4*L*TWIN
    zeros = 4*V/L
    other_pair = 2*L*TWIN
    extra = 8*EXTRA
    assert (1-w/2)**2 > F(1, 2)
    main = U+(1-U)*(1-w/4)*bmin+(4*U-fmax)/8
    err3 = main-twins-zeros-other_pair-extra
    err4 = bmin*(1-(1-w/2)**4)/w-twins-zeros-2*other_pair-extra
    assert err3 > F(".513") and err4 > F(".526")
    one = (1-(1-w)**4+twins)/2
    # For four possible high words, t hits satisfy t <= 1 + choose(t,2).
    two = F(1, 4)+F(6, 4)*4*L*TWIN
    print("error floors and ceilings", *(float(x) for x in (err3, err4, one, two)))
    assert one < F(".482") and two < F(".250010")
    # Synthetic law on the 2L A slots with no empty low input.
    ten = (4*U-1)/9
    assert 0 < ten < 1 and 1+9*ten == 4*U
    assert 90*ten < 4*(2*L)*(2*L-1)*PAIR/L**2
    for z in range(64):
        useful = int(1 <= z <= 3)
        assert useful >= z-z*(z-1)//2
        assert 4*useful >= 3*z-z*(z-1)
    print("adverse ten-hit probability", float(ten))


def trial_words():
    field = Field(22)
    words = {x: 1 ^ (x << 1) ^ (field.power(x, 3) << 23) for x in range(8)}
    stats = Counter()
    counts = positive(127+480*(7+7*11))
    for four in (False, True):
        starts = (0, 4, 0, 4) if four else (0, 0, 4)
        widths = (4, 4, 4, 4) if four else (8, 4, 4)
        count = len(starts)
        for slope in (5, 7, 9, 11):
            tables = {}
            for row, (start, n) in enumerate(zip(starts, widths)):
                for low in range(4):
                    data = []
                    for high in (0, 1):
                        prime_word = norm_word = 0
                        hits = []
                        for i in range(n):
                            label = 127+480*(low+4*high+slope*i)
                            address = start+i
                            tag = words[address] if row < count-2 else address << 23
                            prime = bool(fmpz(label).is_prime())
                            mark = counts[label] % 2
                            assert not prime or mark
                            if prime:
                                hits.append(i)
                                prime_word ^= tag
                            if mark:
                                norm_word ^= tag
                            stats["false marks"] += mark and not prime
                        data.append((prime_word, norm_word, tuple(hits)))
                    tables[row, low] = data
            for lows in product(range(4), repeat=count):
                rows = [tables[row, low] for row, low in enumerate(lows)]
                hist = [Counter(), Counter()]
                votes = Counter()
                for bits in product((0, 1), repeat=count):
                    picked = [r[h] for r, h in zip(rows, bits)]
                    for j in (0, 1):
                        hist[j][reduce(xor, (p[j] for p in picked))] += 1
                    votes.update((r, i) for r, data in enumerate(picked) for i in data[2])
                    stats["worlds"] += 1
                for j in (0, 1):
                    changes = [r[0][j] ^ r[1][j] for r in rows]
                    k = rank(changes)
                    assert len(hist[j]) == 2**k
                    assert set(hist[j].values()) == {2**(count-k)}
                    stats["rank checks"] += 1
                    stats["dependent"] += k < sum(bool(delta) for delta in changes)
                useful = []
                for ri, row in enumerate(rows):
                    hi0, hi1 = (data[2] for data in row)
                    twin = bool(set(hi0) & set(hi1))
                    stats["twin rows"] += twin
                    good = not twin and 1 <= len(hi0)+len(hi1) <= (3 if ri == 0 and not four else 2)
                    if ri >= count-2 and 0 in hi0+hi1:
                        good = False
                        stats["zero index"] += 1
                    if good:
                        useful.append(row[0][0] ^ row[1][0])
                assert all(useful)
                assert rank(useful) == len(set(useful))
                stats["useful repeats"] += len(useful) > len(set(useful))
                best_votes = max(votes.values(), default=0)
                best_support = max((int(i in rows[j][0][2])+int(i in rows[j][1][2])
                                    for j, width in enumerate(widths) for i in range(width)), default=0)
                assert best_votes == best_support*2**(count-1)
                stats["proposals"] += 1
    # Two valid two-hit rows can have the same nonzero address XOR.
    assert ((1 ^ 2) << 23) == ((5 ^ 6) << 23)
    assert rank([3 << 23, 3 << 23]) == 1
    print("toy", dict(stats))
    assert stats["zero index"] and stats["false marks"] and stats["twin rows"]


if __name__ == "__main__":
    large_sieve()
    bounds()
    trial_words()
