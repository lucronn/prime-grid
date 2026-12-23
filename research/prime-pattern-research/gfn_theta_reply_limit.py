"""Check the parity-query lower bound and a 13-bit balanced search schedule."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

from gfn_theta_rectangle_arms import CAP, RISK, SIDE, SURVIVORS, TARGET, UNIT
from gfn_theta_rectangle_arms_audit import upper_exp


def child_losses():
    """Count actual lost singletons and pairs, allowing any overlap between outputs."""
    checks = 0
    for n in range(1, 7):
        full = (1 << n)-1
        for assignment in product((1, 2, 3), repeat=n):
            outputs = [sum(1 << j for j, side in enumerate(assignment) if side & flag)
                       for flag in (1, 2)]
            k = max(mask.bit_count() for mask in outputs)
            guaranteed = comb(n-k, 2)
            for root in range(1 << n):
                for offset in (0, 1):
                    # The side requiring a nonzero dot product.
                    exclusive = full ^ outputs[offset]
                    singles = (exclusive & ~root).bit_count()
                    pairs = comb((exclusive & root).bit_count(), 2)+comb(singles, 2)
                    if n <= 4:
                        lost = [0, 0, 0]
                        for marks in range(1, 1 << n):
                            order = marks.bit_count()
                            if order <= 2 and not marks & ~exclusive:
                                reply = offset ^ ((root & marks).bit_count() % 2)
                                lost[order] += not outputs[reply] & marks
                        assert lost[1:] == [singles, pairs]
                    for reciprocal_odds in (5, 13):
                        assert singles*reciprocal_odds+pairs >= guaranteed
                        checks += 1
    print("Exclusive output tests", checks)


def replacement():
    cases = 0
    for size in range(7):
        # Arbitrary values at no strike, one strike and the actual strike set.
        for root, *others in product(range(2), repeat=size+2):
            actual = others.pop()
            if size == 0:
                actual = root
            elif size == 1:
                actual = others[0]
            error = actual-root-sum(value-root for value in others)
            assert abs(error) <= 2*comb(size, 2)
            cases += 1
    # Two enabled rows, joint strike when two lifts differ by order two.
    k = 8
    joint = sum(x == 0 and (x+2*y) % k == 0
                for x in range(k) for y in range(k))
    assert joint == 2 and joint != 1
    print("Strike remainder checks, actual/independent joint counts", cases, joint, 1)


def axis_mask(m, seed, offset):
    return sum(1 << (j+m*((seed & j).bit_count() % 2 ^ offset)) for j in range(m))


def characters():
    # Bit j of each codeword is the value on seed j. Build by doubling.
    codes = [0]
    for bit in range(11):
        count = 1 << bit
        doubled = [value | (value << count) for value in codes]
        high = ((1 << count)-1) << count
        codes = doubled+[value ^ high for value in doubled]
    assert all(code.bit_count() == 1024 for code in codes[1:])
    assert SIDE//2 <= len(codes)
    for seed in (0, 1, 511, 1024, 1937, 2047):
        for offset in (0, 1):
            mask = axis_mask(SIDE//2, seed, offset)
            assert mask.bit_count() == SIDE//2
            assert all(mask >> (j+(SIDE//2)*((codes[j] >> seed & 1) ^ offset)) & 1
                       for j in range(SIDE//2))
    print("Nonzero Walsh differences", len(codes)-1)


def arm_signatures(m, random_offset):
    """Pack the three measured or inferred parities for each cell across policies."""
    n = 2*m
    arms = [[0]*3 for _ in range(n*n)]
    count = 0
    for seed in range(1 << (m-1).bit_length()):
        for offset in range(1+int(random_offset)):
            first, second = axis_mask(m, seed, offset), axis_mask(m, seed, 0)
            for transpose in (0, 1):
                for i, j in product(range(n), repeat=2):
                    index = j*n+i if transpose else i*n+j
                    which = 0 if first >> i & 1 else 1 if second >> j & 1 else 2
                    arms[index][which] |= 1 << count
                count += 1
    return arms, count


def small_masks():
    for m in (2, 3, 5, 7):
        n = 2*m
        floors = []
        for random_offset in (False, True):
            arms, count = arm_signatures(m, random_offset)
            found = min(((a ^ x) | (b ^ y) | (c ^ z)).bit_count()
                        for (a, b, c), (x, y, z) in combinations(arms, 2))
            floors.append(F(found, count))
        assert floors == [F(1, 4), F(3, 8)]
        print("Axis, pairs, no offset, fair offset", n, comb(n*n, 2), *floors)
        if m == 2:
            missed = 0
            a = b = c = 0
            for i in range(1, 1 << (n*n)):
                support = i ^ (i >> 1)
                x, y, z = arms[(i & -i).bit_length()-1]
                a, b, c = a ^ x, b ^ y, c ^ z
                assert a ^ b ^ c == (support.bit_count() % 2)*((1 << count)-1)
                missed += not (a | b | c)
            assert missed
            print("Fully missed nonempty supports among 65535", missed)
            corners = (0, 3, 4, 7)
            for column in zip(*(arms[i] for i in corners)):
                x, y, z, w = column
                assert not x ^ y ^ z ^ w


def floor_exp(t):
    return upper_exp(t)-t**35/factorial(35)


def prices():
    k = 1 << 21
    unit, cap = F(UNIT), F(CAP)
    square = SURVIVORS*F("1.919270195e-11")
    tv = 3*unit*cap**2/(1-2*unit)
    print("Shared-gate TV and false mark allowance", float(tv), float(square))
    for rho in (F(1), F(".99")):
        p = F("1.781072417990197")*32*rho/333192839
        w = p/(1-p)
        t = SURVIVORS*p
        assert t <= cap and p < F(511, (1 << 17)-1) and 2*k*w < 1
        # log(1-p) >= -p/(1-p)
        miss = floor_exp(2*k*w)
        empty_only = 1-miss
        first = 1-miss*(1+comb(k, 2)*w*w)
        ceiling = first+tv+square
        assert ceiling < F(".49") < F(".50") < empty_only
        hit = 1-upper_exp(t)-2*unit
        odd = (1-upper_exp(2*t))/2-2*unit*cap**2/(1-2*unit)
        tail = cap**3/(1-4*unit)/24
        net = odd+F(3, 8)*(hit-odd-tail)-F(RISK)-square
        assert net > F(TARGET)
        print("Density, union alone, root, ceiling, 13-bit floor", *map(
            float, (rho, empty_only, first, ceiling, net)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    child_losses()
    replacement()
    characters()
    small_masks()
    prices()
