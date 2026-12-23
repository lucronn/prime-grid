"""A single signed Euler product for block selection and local addresses."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from time import process_time

from gfn_theta_line_circle_cofactor import LOG_LOW, Y, exp_upper, log_upper, up
from gfn_theta_line_circle_local import RISK, score, signed_product
from gfn_theta_line_circle_project import B
from gfn_theta_line_linear import FLOOR


def conditioned(k, ceiling=F(49), divisor=None):
    """All contributing primes must be 1 modulo 8 on squarefree inputs."""
    u = B//(divisor or 3*k)
    assert k*u < B
    assert u >= 2_800_000
    # Four logarithms together. Bound both endpoint errors at the smaller cutoff.
    eta = 1/(2*(LOG_LOW*u)**2)
    tails = 6*(16/(LOG_LOW*u)+F(4, 2**64))
    assert log_upper(F(1782, 1781)*(1+eta)/(1-eta))+tails < F(".001")
    harmonic = (log_upper(ceiling**4*u/B)+F(".001"))/4
    residual = exp_upper((log_upper(F(B, u))+F(".001"))/4)
    value = F(0)
    for t in range(k):
        slack = F(2*B, 2*B-t*u)**2
        value += (slack*F(Y, Y-1)**(2*t)*harmonic**t/factorial(t)
                  * (1 if t == k-1 else residual))
    return min(up(value), ceiling)


def tag(j, radix, folded):
    return radix if folded and j == radix-1 else j


def address(word, radix, folded):
    unsigned = min(word, (-word) % (2*radix))
    if unsigned == radix and folded:
        return radix-1
    return unsigned if unsigned < radix-int(folded) else None


def digit_step(tail, size, bits, folded):
    """Counts at each effective threshold, with this prefix prepended."""
    radix = 1 << bits
    result = []
    for j, count in enumerate(tail):
        safe = 1 if j == 0 else min(radix, (1 << (j-1))+int(folded))
        result.append((radix-safe)*size*(size*radix-1)+safe*count)
    return tuple(result)


def loss(weights, digits):
    counts, size = (0,)*len(weights), 1
    for bits, folded in reversed(digits):
        counts = digit_step(counts, size, bits, folded)
        size <<= bits
    previous = F(0)
    cost = F(0)
    for k, bound in enumerate(weights):
        assert previous <= bound
        cost += (bound-previous)*counts[k]
        previous = bound
    return up(RISK*cost/size)


def prices():
    assert signed_product() <= 49
    factors = [conditioned(k) for k in range(1, 11)]
    print("Mixed sieve factors", [round(float(x), 7) for x in factors])
    for digits in (((2, True), (8, False)), ((2, True), (8, True)),
                   ((2, False), (8, False)), ((9, True),),
                   ((2, True), (9, True)), ((3, True), (8, True))):
        debit = loss(factors, digits)
        floors = [score(debit, rho) for rho in (D(1), D(".99"))]
        print("Digit widths and folding, loss, nominal and .99",
              digits, float(debit), *(round(x, 10) for x in floors))
        if digits[0] == (2, True) and digits[-1][0] == 8:
            assert min(floors) > FLOOR
        if sum(b for b, _ in digits) >= 11 or len(digits) == 1:
            assert floors[-1] < FLOOR


def paths():
    checked = errors = 0
    for bits in range(1, 10):
        radix = 1 << bits
        for folded in (False, True):
            for j in range(radix):
                for sign in (-1, 1):
                    word = sign*tag(j, radix, folded) % (2*radix)
                    assert address(word, radix, folded) == j
                    errors += address(word % radix, radix, folded) != j
                    checked += 1
    assert errors
    print("Signed address checks and shorter-word errors", checked, errors)
    pairs = 0
    for first, last, fold1, fold2 in product((1, 2, 3), (1, 2, 3), (False, True), (False, True)):
        a, b = 1 << first, 1 << last
        counts = digit_step(digit_step((0,)*5, 1, last, fold2), b, first, fold1)
        direct = [0]*5
        for i, j in product(range(a*b), repeat=2):
            if i == j:
                continue
            k = 0
            for ix, jx, radix, folded in ((i % a, j % a, a, fold1), (i//a, j//a, b, fold2)):
                weight = tag(jx, radix, folded)
                if weight:
                    k = max(k, radix.bit_length()+1-(weight & -weight).bit_length())
                if ix != jx:
                    break
            for t in range(k):
                direct[t] += 1
            pairs += 1
        assert tuple(direct) == counts
    print("Ordered shared paths", pairs)


def unary(limit):
    euler, other = {}, {}
    for j in range(-isqrt(limit)-1, isqrt(limit)+2):
        m = j*(3*j+1)//2
        if m <= limit:
            euler[m] = 1 if j % 2 == 0 else -1
        m = j*(12*j+1)
        if m <= limit:
            other[m] = 1
    return euler, other


def convolve(left, right, limit):
    out = [0]*(limit+1)
    for a, u in left.items():
        for b, v in right.items():
            if a+b <= limit:
                out[a+b] += u*v
    return out


def literal():
    limit = 12_288
    euler, other = unary(2*limit)
    folded = convolve(euler, other, limit)
    positive = convolve(dict.fromkeys(euler, 1), other, limit)
    doubled = convolve(euler, {2*m: v for m, v in euler.items()}, 2*limit)
    checks = wrong = negatives = zeros = 0
    for t in range(1, limit+1, 3):
        n = 16*t+1
        ordinary = signed = 0
        for y in range(1, isqrt(n//8)+1):
            square = n-8*y*y
            if isqrt(square)**2 == square:
                ordinary += 1
                signed += 1 if y % 2 == 0 else -1
        assert ordinary == positive[t] and signed == folded[t] and doubled[2*t] == 2*signed
        wrong += doubled[2*t] != signed
        negatives += signed < 0
        zeros += signed == 0 < ordinary
        checks += 1
    assert wrong and negatives and zeros
    print("Signed forms, omitted division failures, negative, cancellations", checks, wrong, negatives, zeros)


def scan(euler, other, anchor, step, length, weights):
    # One coefficient of a product with a reversed rank mask.
    out = 0
    for i in range(length):
        if not weights[i]:
            continue
        target = anchor+i*step
        out += weights[i]*sum(euler.get(target-m, 0) for m in other if m <= target)
    return out


def decode(group):
    """Two folded signed reads, first low and then high digit."""
    high = len(group)//4
    first = sum(tag(i % 4, 4, True)*v for i, v in enumerate(group)) % 8
    low = address(first, 4, True)
    if low is None:
        return None
    last = sum(tag(i, high, True)*v for i, v in enumerate(group[low::4]))
    index = address(last % (2*high), high, True)
    return None if index is None else index*4+low


def clean(group, index):
    if abs(group[index]) != 1:
        return False
    high = len(group)//4
    for i, value in enumerate(group):
        if i == index or not value:
            continue
        if tag(i % 4, 4, True)*value % 8:
            return False
        if i % 4 == index % 4 and tag(i//4, high, True)*value % (2*high):
            return False
    return True


def panels():
    checks = clear = polluted = 0
    widths = (4, 8, 32)
    singletons = dict.fromkeys(widths, 0)
    overfull = dict.fromkeys(widths, 0)
    inputs = set()
    for h in (160, 640, 1120, 4480):
        assert h % 3 == 1 and h % 16 == 0
        base, step = h//16, 3*h//16
        length = 1024
        limit = base+step*(length-1)
        euler, other = unary(limit)
        before = process_time()
        entries = convolve(euler, other, limit)[base::step]
        elapsed = process_time()-before
        assert len(entries) == length
        inputs.update(1+h*(1+3*i) for i in range(length))
        start = process_time()
        for stride in (1, 2, 4, 8):
            for width in (8, 32, 64, 128):
                for first in (0, length-stride*width):
                    masks = ([1]*width, list(range(width)), [tag(i % 4, 4, True) for i in range(width)])
                    for row in masks:
                        direct = sum(x*entries[first+stride*i] for i, x in enumerate(row))
                        assert direct == scan(euler, other, base+first*step, stride*step, width, row)
                        checks += 1
        mask_time = process_time()-start
        for width in widths:
            for first in range(0, length, width):
                group = entries[first:first+width]
                bitmap = sum((v % 2) << j for j, v in enumerate(group))
                if bitmap.bit_count() > 1:
                    overfull[width] += 1
                if bitmap.bit_count() != 1:
                    continue
                singletons[width] += 1
                index = bitmap.bit_length()-1
                assert index == next(j for j, v in enumerate(group) if v % 2)
                if width == 4:
                    continue
                if clean(group, index):
                    assert decode(group) == index
                    clear += 1
                else:
                    polluted += decode(group) != index
        print("H, unary sizes, full prefix and 96 query CPU ms", h, len(euler), len(other),
              round(elapsed*1000, 3), round(mask_time*1000, 3))
    print("Masks, distinct norms, singleton and multi-odd blocks", checks, len(inputs),
          singletons, overfull)
    print("Clear decodes and errors outside promise", clear, polluted)
    assert clear and polluted
    group = [0]*1024
    for i in range(1024):
        # Interference in the chosen class vanishes at both precisions.
        other = i ^ 4
        group[other] = 512
        group[i ^ 1] = -8
        for sign in (-1, 1):
            group[i] = sign
            assert decode(group) == i
        group[i] = group[other] = group[i ^ 1] = 0
    print("Full-width signed planted paths", 2048)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 45
        prices()
    paths()
    literal()
    panels()
