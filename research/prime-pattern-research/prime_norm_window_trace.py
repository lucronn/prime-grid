"""Trace identities for individual signs, using integer and binary arithmetic."""

from collections import Counter
from functools import cache
from math import gcd
from random import Random

from flint import arb, ctx, fmpz_poly, nmod_poly

from prime_norm_half_jump import rank
from prime_norm_window_signs import minus, normalized
from prime_norm_window_ternary import axis, square_root


Z = fmpz_poly([0, 1])


def real_trace(poly, q):
    """Half the Ramanujan sum over all units."""
    d = q//3
    value = d*(2*poly[0]-poly[d]-poly[2*d])
    assert value % 2 == 0
    return int(value//2)


def ring_power(value, exponent, modulus):
    result = fmpz_poly([1])
    while exponent:
        if exponent % 2:
            result = result*value % modulus
        exponent //= 2
        if exponent:
            value = value*value % modulus
    return result


@cache
def weight(q):
    h = (q-1)//2
    return fmpz_poly([h-min(i, q-i) for i in range(q)])


def weighted(indices, q, exponent):
    d = q//3
    modulus = Z**q-1
    lower = Z**d-1
    product = fmpz_poly([1])
    for j in indices:
        a = j*pow(2, -1, q) % q
        product = (product*(Z**a+Z**(-a % q))) % modulus
    x = weight(q)
    y = weight(d)
    plain = real_trace(product, q)
    assert real_trace(x, q) == q*q//9
    direct = real_trace(product*ring_power(x, exponent, modulus) % modulus, q)
    # Trace the first three powers down, then use the relative cubic.
    traces = []
    for _ in range(3):
        traces.append(fmpz_poly([3*product[i] for i in range(0, q, 3)]))
        product = product*x % modulus
    for i in range(3, exponent+1):
        traces.append(y*(9*traces[-1]-6*traces[-2]+traces[-3]) % lower)
    assert real_trace(traces[exponent], d) == direct
    return direct, plain


def integer_tests():
    stats = Counter()
    rng = Random(234)
    for depth in range(2, 7):
        q = 3**depth
        for length in (1, 2, 5, 8):
            h = (q-1)//2
            cases = [[h, h+1]*length, [0, h]*length]
            cases += [[rng.randrange(q) for _ in range(2*length)] for _ in range(5)]
            for indices in cases:
                value, plain = weighted(indices, q, length+1)
                expected = sum(minus(j, q) for j in indices) % 2
                assert value and (value < 0) == expected
                stats["arbitrary"] += 1
                stats["zero plain"] += plain == 0
                stats["reversed plain"] += bool(plain and (plain < 0) != expected)
                stats["longest"] = max(stats["longest"], abs(value).bit_length())
        for size in (8, 16, 64):
            if 2*size >= q:
                continue
            for target in range(0, 36, 3):
                roots = [normalized(target, t, depth) for t in axis(size, 8)]
                indices = [size+s*w for w in roots for s in (1, -1)]
                count = sum(abs(2*w-q) < 2*size for w in roots)
                value, _ = weighted(indices, q, len(roots)+1)
                assert value and (value < 0) == count % 2
                stats["rectangles"] += 1
                stats["odd"] += count % 2
    assert stats["zero plain"] and stats["reversed plain"] and stats["odd"]
    print("integer", dict(stats))


def theta(index, q):
    return (1 << (index % q)) ^ (1 << (-index % q))


def normal_word(index, q):
    value = 0
    power = 1
    while power < q:
        value ^= theta(2*index*power, q)
        power *= 3
    return value


def packed(poly):
    return sum(int(bit) << i for i, bit in enumerate(poly))


def binary_polynomial(bits):
    return nmod_poly([(bits >> i) & 1 for i in range(bits.bit_length())], 2)


def inverse(bits, modulus):
    poly = binary_polynomial(bits)
    common, left, _ = poly.xgcd(modulus)
    assert common == nmod_poly([1], 2)
    assert (left*poly) % modulus == common
    return packed(left)


def reduce_word(bits, d):
    mask = (1 << d)-1
    high = bits >> (2*d)
    return (bits & mask) ^ high ^ ((((bits >> d) & mask) ^ high) << d)


def binary_trace(left, right, q):
    """Use the full trace after multiplying by a primitive cube root."""
    d = q//3
    bits = left
    value = 0
    while bits:
        index = (bits & -bits).bit_length()-1
        bits ^= 1 << index
        value ^= (right >> (-index % q)) ^ (right >> ((d-index) % q))
    return value % 2


def inverted(index, q):
    if not index:
        return 0
    scale = gcd(index, q)
    return scale*pow(index//scale, -1, q//scale)


def binary_tests():
    stats = Counter()
    for depth in range(1, 7):
        q = 3**depth
        d = q//3
        modulus = binary_polynomial(1 | (1 << d) | (1 << (2*d)))
        words = [normal_word(i, q) for i in range(q)]
        dual = [0]+[inverse(theta(i, q), modulus) for i in range(1, q)]
        assert rank(reduce_word(words[i], d) for i in range(1, q, 3)) == d
        for j in range(q):
            expected = minus(j, q)
            assert binary_trace(words[1], dual[inverted(j, q)], q) == expected
            assert binary_trace(words[j], dual[1], q) == expected
            stats["wrong orientation"] += binary_trace(words[1], dual[j], q) != expected
            stats["one layer"] += binary_trace(theta(2*j, q), dual[1], q) != expected
            stats["signs"] += 1
            if j % 3 != 1:
                continue
            assert binary_trace(words[1], words[j], q) == int(j == 1)
            recovered = 0
            for h in range(1, q, 3):
                if minus(h, q):
                    recovered ^= words[h*j % q]
            assert reduce_word(recovered, d) == dual[j]
            stats["basis"] += 1
        for size in (4, 16, 64):
            if 2*size >= q:
                continue
            for target in range(0, q, 3):
                free = range(-size//8, -size//8+size//4)
                roots = [normalized(target, t, depth) for t in free]
                direct = sum(abs(2*w-q) < 2*size for w in roots) % 2
                one_inverse = per_index = 0
                for w in roots:
                    for j in ((size+w) % q, (size-w) % q):
                        one_inverse ^= words[j]
                        per_index ^= dual[inverted(j, q)]
                assert binary_trace(one_inverse, dual[1], q) == direct
                assert binary_trace(words[1], per_index, q) == direct
                stats["aggregates"] += 1
                if len({w % d for w in roots}) != len(roots):
                    continue
                for value in (one_inverse, per_index):
                    reduced = reduce_word(value, d)
                    assert reduced & int("110"*(2*d//3), 2)
                stats["full degrees"] += 1
    assert stats["one layer"] and stats["wrong orientation"]
    print("binary", dict(stats))


def isolators():
    weights = []
    for depth in range(2, 10):
        q = 3**depth
        d = q//3
        signs = nmod_poly([minus(pow(2, i, q), q) for i in range(d)], 2)
        period = binary_polynomial(1 | (1 << d))
        correction = inverse(packed(signs), period)
        third = d//3
        mask = (1 << third)-1
        changed = (correction ^ (correction >> third)) | (correction ^ (correction >> (2*third)))
        weights.append((correction.bit_count(), (changed & mask).bit_count()))
    print("inverse and top weights", weights)



def balanced(value, rounds, refine=0):
    for shift in reversed(range(rounds)):
        value = (value+1/value) / (1 << ((1 << shift)+1))
    for _ in range(refine):
        value = (value+1/value)/2
    return value


def bounded_tests():
    stats = Counter()
    for q in (9, 27, 81, 243):
        h = (q-1)//2
        angles = [2*(arb(j)/q).cos_pi()*(-1)**j for j in range(q)]
        X = [1/angles[j*h % q]**2 for j in range(q)]
        for length in (1, 4, 8):
            choices = ([h, h+1]*length, [0, h]*length,
                       [((q//4+3)*i+2) % q for i in range(2*length)])
            for indices in choices:
                rounds = (2*length*q.bit_length()-1).bit_length()
                simple = refined = shifted = arb(0)
                for k in range(1, q, 3):
                    original = smooth = arb(1)
                    for index in indices:
                        value = angles[index*k % q]
                        original *= value
                        smooth *= balanced(value, (q.bit_length()-1).bit_length(), 6)
                    raw = original
                    for _ in range(rounds):
                        raw = (raw+1/raw)/2
                    stats["unscaled large"] += abs(raw) > 2
                    reduced = balanced(original, rounds)
                    assert abs(reduced) > arb(".49999") and abs(reduced) < arb("2.00001")
                    assert abs(smooth) > arb(".99999") and abs(smooth) < 2
                    simple += X[k]*reduced
                    refined += X[k]*smooth
                    shifted += X[k*pow(2, -1, q) % q]*reduced
                    stats["embeddings"] += 1
                sign = (-1)**sum(minus(j, q) for j in indices)
                other = (-1)**sum(minus(2*j, q) for j in indices)
                assert simple*sign*9/q**2 > arb(".27")
                assert refined*sign*9/q**2 > arb(".72")
                assert shifted*other*9/q**2 > arb(".27")
                stats["mistargeted"] += sign != other
                stats["products"] += 1
    assert stats["mistargeted"] and stats["unscaled large"]
    print("bounded", dict(stats))


def phase_tests():
    stats = Counter()
    for a in range(1, 8):
        depth = 3*a+1
        D, q = 3**a, 3**depth
        for n in (31, 127, 511):
            slopes = {}
            for h in range(D):
                y = 16*h+3
                z = square_root(n-3*y*y, depth)
                w = z*pow(4, -1, q) % q
                lam = -32*n*pow(z, -3, D) % D
                order = 0
                while y % 3**(order+1) == 0 and order < a:
                    order += 1
                slopes.setdefault(order, Counter())[lam] += 1
                linear = -12*D*y*pow(z, -1, q) % q
                for i in (-5, -1, 1, 4):
                    calculated = (w+linear*i+3*D**2*lam*i*i) % q
                    assert (16*calculated**2+3*(y+16*D*i)**2-n) % q == 0
                    assert calculated % 3 == 1
                    stats["points"] += 1
                    stats["linear errors"] += calculated != (w+linear*i) % q
            for order, counts in slopes.items():
                stride = 3**min(a, 2*order+3)
                residue = min(counts) % stride
                assert set(counts) == set(range(residue, D, stride))
                assert len(set(counts.values())) == 1
                stats["shells"] += 1
    assert stats["linear errors"]
    print("quadratic phases", dict(stats))


def fourier_tests():
    stats = Counter()
    for depth in range(2, 6):
        q = 3**depth
        d = q//3
        units = [j for j in range(q) if j % 3]
        for b in units:
            support = [j for j in units if minus(b*j, q)]
            for k in units:
                e = k*pow(2*b, -1, q) % q
                lhs = 0
                for j in support:
                    for offset in (0, 2*e, 4*e):
                        lhs ^= 1 << ((k*j+offset) % q)
                rhs = (1 << e) ^ (1 << (3*e % q))
                assert reduce_word(lhs ^ rhs, d) == 0
                stats["unit transforms"] += 1
        # Homogenized recurrence for 2 cos(d arccos((2-64/q²)/2)).
        denominator = q*q
        a, b = 2, 2*denominator-64
        for _ in range(2, d+1):
            a, b = b, (2*denominator-64)*b-denominator**2*a
        numerator = b+denominator**d
        assert gcd(numerator, denominator) == 1
        assert -denominator**d <= numerator < 0
        stats["norms"] += 1
    print("Fourier", dict(stats))


def sizes():
    K = 209590324
    m = 166096402
    log2, log3 = arb(2).log(), arb(3).log()
    logq = K*log3
    a = (K-1)//3
    assert K == 3*a+1
    log_error = 6*log2+5*arb(a+1).log()/2-a*log3/4
    log_power = m*log2+log_error+logq.log()
    assert -27682663 < log_error/log2 < -27682662
    assert 138413767 < log_power/log2 < 138413768
    assert (2**27)*log3 > arb(24).log()+(m-2)*log2
    assert logq < (2**29)*log2
    assert arb.pi()**2 < arb("9.9")
    print("discrepancy log2", log_error/log2, "unrounded power log2", log_power/log2)
    for segments, start in ((False, 13385972), (True, 6692986)):
        margins = []
        for count in (start-1, start):
            r = count*(2 if segments else 1)
            bound = arb(6 if segments else 3).log()+r*arb(6).log()+arb(r+2).lgamma()
            margins.append(bound-logq)
        assert margins[0] < 0 < margins[1]
        print("minimum", "segments" if segments else "units", start, "log margins", *margins)



if __name__ == "__main__":
    ctx.prec = 144
    integer_tests()
    binary_tests()
    isolators()
    bounded_tests()
    phase_tests()
    fourier_tests()
    sizes()
