"""Checks for folded power traces on the smooth and Gaussian prime grids."""

from itertools import product
from math import gcd, isqrt, prod

import numpy as np
from flint import ctx, fmpz, fmpz_mat

from grid_parallel_transfer import smooth_constant


def val2(n):
    assert n
    return (n & -n).bit_length() - 1


def parameters():
    m, s = 160044210, 110730957
    base = smooth_constant()
    scale = fmpz.primorial_ui(2_000_000) // 6 * base
    multiple = scale * base**2
    assert scale.bit_length() == 3026094
    assert multiple.bit_length() == 3311580
    assert int(multiple % 65536) == 41533
    assert val2(int(multiple**2 % 65536) - 1) == 3
    assert 2*(m-s) + 4*scale.bit_length() + 75 <= s
    assert m - s + 1 == 49313254
    assert m + (144*scale**2).bit_length() == 166096404
    assert 332192810 - s == 221461853
    print("Gap steps, minimum word length, padded group bits",
          m-s+1, 2*(s-4), (s-1)*(m-s+2))


def power(values, exponent, modulus):
    result = np.ones_like(values)
    for bit in bin(exponent)[2:]:
        result = result*result % modulus
        if bit == "1":
            result = result*values % modulus
    return result


def literal():
    # Explicitly compare columns of the two power maps, split into small blocks.
    m, s = 4, 3
    multiple = 35
    c = (1+144*(1 << m)) << m
    totals = [1, 1]
    for j in (1, 5, 7):
        n = 1+c*j*j
        assert n*n < 2**63
        counts = [0, 0]
        for first in range(1, n, 1 << 15):
            block = np.arange(first, min(n, first+(1 << 15)), dtype=np.int64)
            units = block[np.gcd(block, n) == 1]
            base = power(units, multiple**2, n)
            for i, t in enumerate((m+4, s-1)):
                shifted = power(base, 1+(9 << t), n)
                counts[i] += int(np.count_nonzero(shifted == base))
        assert counts[0] == counts[1] << (2*int(fmpz(n).is_prime()))
        totals = [a*b for a, b in zip(totals, counts)]
        print("Explicit unit maps", n, counts)
    assert totals[0] == 4*totals[1]
    print("Product traces", totals)


def controls():
    # Small instances only. The cyclic component sizes are independent controls.
    labels = [49] + [j for j in range(289, 512) if gcd(j, 6) == 1]
    multiple = 35*prod(labels)**2
    assert len(labels) == 76
    expected = {32: [319, 335, 403, 437, 497], 34: [313, 421, 481],
                36: [353, 385, 395, 419, 461, 497, 503]}
    for m, hits in expected.items():
        s = (2*m+28)//3
        w = 1 + (144 << m)
        folded = w*multiple**2
        assert val2(folded - 1) == 3
        traces = [1]*6
        dimension = 1
        primes = []
        for j in labels:
            n = 1 + (w*j*j << m)
            assert (j*j << (m-s)) < 1 << s
            assert ((12*j)**2 << (2*(m-s))) + 1 < 1 << s
            assert isqrt(j*j-576)**2 != j*j-576
            parts = [(int(p), e) for p, e in fmpz(n).factor()]
            assert all(fmpz(p).is_prime() for p, _ in parts)
            assert prod(p**e for p, e in parts) == n
            orders = [(p-1)*p**(e-1) for p, e in parts]
            dimension *= prod(orders)
            prime = bool(fmpz(n).is_prime())
            if prime:
                primes.append(j)
            else:
                assert max(val2(k) for k in orders) < s
            shifts = (folded-multiple**2, 9*multiple**2 << (s-1),
                      (folded**2-1) << (s-4), (folded**2-1) << (s-5),
                      1 << s, 1 << (s-1))
            counts = [prod(gcd(k, t) for k in orders) for t in shifts]
            for idx, stride in ((0, m-s+1), (2, 1), (4, 1)):
                assert counts[idx] == counts[idx+1] << (stride*prime)
            if prime:
                # The reduced multiple may share primes with w.
                correction = gcd(w, 9*(multiple//j)**2)
                assert counts[0]*w == (n-1)*correction
                assert counts[2] == 1 << s
            traces = [a*b for a, b in zip(traces, counts)]
        assert primes == hits
        for idx, stride in ((0, m-s+1), (2, 1), (4, 1)):
            assert traces[idx] == traces[idx+1] << (stride*len(hits))
            assert val2(dimension) - val2(traces[idx+1]) == (m-s+1)*len(hits)
        print("Reduced exponent, threshold, primes, trace ratios", m, s, hits,
              [traces[i]//traces[i+1] for i in (0, 2, 4)])


def solution_bits(rows, cyclic_bits):
    smith = fmpz_mat(rows).snf()
    values = [int(smith[i, i]) for i in range(min(smith.nrows(), smith.ncols()))]
    powers = [val2(x) for x in values if x]
    bits = (smith.ncols()-len(powers))*sum(cyclic_bits)
    bits += sum(min(a, b) for a in powers for b in cyclic_bits)
    return bits, max(powers, default=0)


def word_rows(word):
    # The toy odd folded exponent has the same valuation at D-1.
    folded = 35**2*(1+(144 << 9))
    rows = []
    for i, letter in enumerate(word):
        a, b = i, (i+1) % len(word)
        if letter.islower():
            a, b = b, a
        row = [0]*len(word)
        row[b] += 1
        row[a] -= 2 if letter.upper() == "F" else folded
        rows.append(row)
    return rows


def words():
    m, s = 9, 7
    positive = [m]+[s-2]*(m-s+1)
    negative = [s-1]*(m-s+2)
    assert sum(positive) == sum(negative)
    checks = 0
    for length in range(1, 2*(s-4)+1):
        different = 0
        for word in product("FfTt", repeat=length):
            rows = word_rows(word)
            yes, bound = solution_bits(rows, positive)
            no, _ = solution_bits(rows, negative)
            assert bound <= length//2+3
            different += yes != no
            checks += 1
        if length < 2*(s-4):
            assert not different
        else:
            assert different
    for group, expected in ((positive, 1), (negative, 0)):
        high = solution_bits(word_rows("FFFfffTT"), group)[0]
        low = solution_bits(word_rows("FFffTT"), group)[0]
        assert high-low == expected
        assert sum(group)-low == (m-s+1)*expected
    print("All trace words through length six, distinguishing words", checks, different)


def networks():
    # Every system of three multiplication constraints on two variables and 1.
    positive, negative = [6, 3, 3], [4, 4, 4]
    choices = set()
    for a, b, c in product(range(3), repeat=3):
        row = [0, 0, 0]
        row[a] += 1
        row[b] += 1
        row[c] -= 1
        choices.add(tuple(row[:2]))
    checks = 0
    for rows in product(choices, repeat=3):
        yes, bound = solution_bits(rows, positive)
        no, _ = solution_bits(rows, negative)
        assert bound <= 3 and yes == no
        checks += 1
    chain = [[2, -1, 0, 0], [0, 2, -1, 0], [0, 0, 2, -1], [0, 0, 0, 2]]
    assert solution_bits(chain, positive)[0]+2 == solution_bits(chain, negative)[0]
    print("Three-relation systems, successful four-step chain", checks, True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    parameters()
    literal()
    controls()
    words()
    networks()
