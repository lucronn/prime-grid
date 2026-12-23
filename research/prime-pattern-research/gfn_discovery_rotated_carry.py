"""Signed host oracle for a five-by-six carry when S need not divide C."""

from collections import Counter
from math import gcd, prod
from random import Random

from gmpy2 import mpz

from gfn_discovery_even_one import ALPHA_LIMIT, OnePlan, bounds
from gfn_discovery_parity_check import (
    GUARD, HIGH, K, LIMIT, LOW, N, ORDER, R, RATIO, Plan, center, dot, guard_check, mont,
    nearest, paired, shift, square, value,
)
from gfn_discovery_parity_grid import PRIMES
from gfn_shift_four import ENDS
from gfn_skip_layers import half, layers
from gfn_skip_middle_cut import octet, root, times


VARIABLE = PRIMES[6:11]
FIXED = PRIMES[:6]
S, T = prod(VARIABLE), prod(FIXED)
RADICES = tuple((16*d)**4 for d in ENDS)
# Arithmetic stress case with two of the five planes already aligned.
SQUARE = (600_002*VARIABLE[1]*VARIABLE[2])**2


def ranges():
    guard_check()
    words = bounds(15)
    assert LOW <= min(RADICES) <= max(RADICES) <= HIGH
    assert S*T >= RATIO*max(*RADICES, SQUARE)**2
    assert T >= 344*RATIO*HIGH
    peaks = []
    for q in VARIABLE:
        assert (q-1) % ORDER == 0 and (q-1) % (2*N)
        forward = layers(q, False)[-1]
        raw = max(half.raw_bounds(q, half.folded_bound(forward, q), 0xff))
        # Five nearest bins of width K also cover the primes below K.
        prefix = K//2+2*abs(q-K)
        correction = (LIMIT*q+prefix*(q//2))//R
        join = 3*prefix
        assert max(raw+prefix, 2*correction, join) < LIMIT
        pad = max(2*(K-q), q-K)
        assert pad < q//4 and max(layers(q, True)) < LIMIT
        peaks.append((raw, prefix, raw+prefix, 2*correction, join))
    print("Minimum Q/C² on the capped fourth powers", S*T/max(RADICES)**2)
    print("Raw, prefix, input, correction pair and join maxima", *map(max, zip(*peaks)))
    return words


def scale_checks():
    """The two verifier rows require small positive powers of S/C, and their inverses."""
    assert S**682 < LOW**682
    obstructions = 0
    for radix in RADICES:
        # For a reduced 1024-digit ring the largest power still fits before shifting.
        modulus = mpz(radix)**1024+1
        inverse = radix*pow(mpz(S), -1, modulus) % modulus
        for j in (1, 2, 341, 511, 661, 682):
            positive = -mpz(S)**j*mpz(radix)**(1024-j) % modulus
            assert positive*pow(inverse, j, modulus) % modulus == 1
        for q in VARIABLE:
            omega = root(q, ORDER)
            # The determinant of multiplication by a square must be square.
            for i in range(1, 128, 2):
                t = pow(omega, i, q)
                determinant = t*pow(t-pow(radix, 8, q), -1, q) % q
                if pow(determinant, q//2, q) == q-1:
                    assert pow(t, ORDER//2, q) == q-1
                    obstructions += 1
                    break
    assert obstructions == len(RADICES)*len(VARIABLE)
    print("Scale pairs and octet nonsquare determinants", 6*len(RADICES), obstructions)


def fold(x, q):
    assert -LIMIT <= x < LIMIT
    out = x-q*((4*x+LIMIT)//R)
    assert abs(out) <= K//2+2*abs(q-K)
    return out


def terminal(left, right, w, radix, q, fault=None):
    """Preweighted octets. Return the two inverse arms still scaled by C^i."""
    adjusted = w*pow(radix, -8, q) % q
    sides = []
    for sign, inputs in ((1, left), (-1, right)):
        raw = octet(inputs, sign, w if fault == "root" else adjusted, q, False)
        total = 0
        prefixes = []
        for u in raw:
            prefixes.append(total)
            total = fold(total+u, q)
        t = sign*w
        factor = t*pow(t-pow(radix, 8, q), -1, q) % q
        correction = times(total, factor, q, True)
        if fault == "inclusive":
            prefixes = prefixes[1:]+[total]
        sides.append((prefixes, correction))

    (a, da), (b, db) = sides
    common, diff = fold(da+db, q), fold(da-db, q)
    plain, weighted = [], []
    for x, y in zip(a, b, strict=True):
        low, high = common-x-y, diff-x+y
        assert max(abs(low), abs(high)) < LIMIT
        plain.append(low-q*(low//K))
        weighted.append(times(high, pow(w, -1, q), q, False))
    assert all(-((q+3)//4) <= v <= q+(q+3)//4 for v in plain+weighted)
    return plain+weighted


def physical_roots(rng, stats):
    """Check (X-C)k=Xc directly on each signed child after undoing the join."""
    for q in VARIABLE:
        omega = root(q, ORDER)
        bound = layers(q, False)[-1]
        for index in half.INDICES:
            w = pow(omega, 1+2*int(f"{index:017b}"[::-1], 2), q)
            radix = RADICES[index % len(RADICES)]
            undo = [pow(radix, -i, q) for i in range(8)]
            for data in half.samples(bound, q, rng):
                joined = terminal(data[:8], data[8:], w, radix, q)
                for sign, part in ((1, data[:8]), (-1, data[8:])):
                    t = sign*w
                    u = [v*r % q for v, r in zip(part, undo, strict=True)]
                    c = [sum(u[i]*u[(j-i) % 8]*(t if i > j else 1)
                             for i in range(8)) % q for j in range(8)]
                    k = [(joined[j]+t*joined[j+8])*(R//2)*undo[j] % q for j in range(8)]
                    for i in range(8):
                        assert ((k[i-1]-c[i-1])*(t if i == 0 else 1)-radix*k[i]) % q == 0
                    stats["physical octets"] += 1


def solve(c, radix, modulus):
    """Direct coefficient recurrence for (J-C)k=Jc, independent of the octets."""
    k = [0]*len(c)
    k[0] = center(sum(x*pow(radix, i, modulus) for i, x in enumerate(c))
                  *pow(1+pow(radix, len(c), modulus), -1, modulus), modulus)
    k[-1] = center(c[-1]-radix*k[0], modulus)
    for i in range(len(c)-2, 0, -1):
        k[i] = center(c[i]+radix*k[i+1], modulus)
    assert (k[0]-c[0]-radix*k[1]) % modulus == 0
    return k


def divide(c, k, radix, divisor=S):
    previous = shift([x-y for x, y in zip(c, k, strict=True)])
    result = []
    for x, y in zip(k, previous, strict=True):
        d, rem = divmod(radix*x+y, divisor)
        assert rem == 0
        result.append(d)
    return result


def plane_square(image, radix, q, fault=None):
    """Use n=16 with the physical N/8 normalization on the inverse words."""
    w = root(q, 4)
    left, right = [], []
    for i in range(8):
        weight = pow(radix, i, q)
        x = times(image[i], weight, q, True)
        y = times(image[i+8], weight*w, q, True)
        left.append(x+y)
        right.append(x-y)
    arms = terminal(left, right, w, radix, q, fault)
    return [times(x, (N//16)*pow(radix, -(i % 8), q), q, True)
            for i, x in enumerate(arms)]


def inverse_words(p, c, image, words, stats):
    rows = [[] for _ in c]
    for j, (q, denominator, target, _) in enumerate(p.fields):
        filtered = j < 5 and p.radix % q != 0
        reference = solve(c, p.radix, q) if filtered else c
        expected = [center(x*target*pow(denominator, -1, q), q) for x in reference]
        if image is None:
            actual = expected
        elif filtered:
            actual = plane_square(image[j], p.radix, q)
            if any(image[j]):
                for fault in ("root", "inclusive"):
                    bad = plane_square(image[j], p.radix, q, fault)
                    stats["bad "+fault] += any((x-y) % q for x, y in zip(bad, expected, strict=True))
            stats["filtered planes"] += 1
        else:
            actual = [center(x*(N//8)*pow(R, -1, q), q) for x in square(image[j])]
            stats["ordinary planes"] += 1
        for row, x, y in zip(rows, actual, expected, strict=True):
            assert abs(x) <= words[q] and (x-y) % q == 0
            row.append(x)
    return rows


def update(p, c, rows, draws, factor, stats):
    data = [p.transport(row, x & 1, stats) for row, x in zip(rows, c, strict=True)]
    k = [row[0] for row in data]
    assert all(x % 2 == 0 for x in k)
    exact = divide(c, k, p.radix, p.s)
    whole, frac, weights = p.projection(factor)
    projected = []
    for i, d in enumerate(exact):
        _, transfer, _, _ = data[i]
        _, _, sent, beta = data[i-1]
        incoming = sent if i else [-w for w in sent]
        v = [mont(x*center(p.radix, q)+y, q)
             for x, y, q in zip(transfer, incoming, FIXED, strict=True)]
        total = dot(p.k, v)
        m = p.divisor
        alpha = (total+m*beta+m) % (2*m)-m
        assert abs(alpha) <= ALPHA_LIMIT[15] and d % 2 == beta
        assert alpha*T-sum(w*x*(T//q) for w, x, q in zip(p.k, v, FIXED, strict=True)) == m*d
        low = paired(v, weights)
        estimate = (alpha*((whole << 32)+frac) << 16)+low
        assert abs(p.radix*estimate-(factor*d << 48)) < 4*p.radix << 32
        h = alpha*whole+((alpha*frac+((low+(draws[i] << 32)) >> 16)) >> 32)
        assert h == (estimate+(draws[i] << 32)) >> 48 and abs(h) <= 10_801_059
        projected.append((v, alpha, h, beta))

    digits = []
    image = [[] for _ in p.fields]
    outputs = [p.output_weights(factor, j) for j in range(11)]
    for i, (v, alpha, h, beta) in enumerate(projected):
        previous = projected[i-1][2] if i else -projected[-1][2]
        e = factor*exact[i]-p.radix*h+previous
        assert abs(e) <= p.radix and e % 2 == (beta ^ (previous & 1))
        digits.append(e)
        for j, (q, _, _, scale) in enumerate(p.fields):
            row = outputs[j]
            if j < 5:
                legacy = paired(v+[alpha, previous], row)
                num = legacy+h*center(-p.radix*R*scale, q)
                stats["missing local carry"] += (num-legacy) % q != 0
            else:
                num = paired([h, previous], row[:2])+v[j-5]*row[2]
            x = mont(num, q)
            assert abs(x) < q and (x-e*scale) % q == 0
            image[j].append(x)
        stats["coordinates"] += 1
    return digits, image


def replay(radix, rng, words, stats, *, plan=None):
    if plan is None:
        p = OnePlan(Plan(VARIABLE, FIXED, 344, stats), bits=15)
        p.radix = radix
        del p.d
    else:
        p = plan
        assert p.radix == radix and tuple(p.fixed) == FIXED and p.bits == 15
    assert LOW <= radix <= HIGH and radix % 2 == 0 and radix % 3
    modulus = mpz(radix)**16+1
    assert gcd(p.s, modulus) == 1
    decode = mpz(radix)*pow(mpz(p.s), -1, modulus) % modulus
    limit = int(GUARD*p.s*T)
    for start in (1, 3):
        coeffs = [limit, 0, -limit, 2, limit-1, -2, 1-limit, 0]
        coeffs.extend(rng.randint(-limit, limit) for _ in range(8))
        for i in range(1, 16, 2):
            coeffs[i] -= coeffs[i] & 1
        image = None
        for step, a in enumerate((start, 1, 3, 3, 1, 3, 1, 1, 3)):
            if step:
                before = decode*value(digits, radix) % modulus
                coeffs = square(digits)
                diagonal = [0 if i % 2 else (digits[i//2] ^ digits[8+i//2]) & 1 for i in range(16)]
                assert diagonal == [x % 2 for x in coeffs]
                assert max(map(abs, coeffs)) <= limit
            inverse = inverse_words(p, coeffs, image, words, stats)
            draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(14)]
            digits, image = update(p, coeffs, inverse, draws, a, stats)
            result = decode*value(digits, radix) % modulus
            if step:
                assert result == a*before**2 % modulus
                stats["connected squares"] += 1
            else:
                assert result == a*decode**2*value(coeffs, radix) % modulus
                stats["guard vectors"] += 1
            plain = divide(digits, solve(digits, radix, p.s), radix, p.s)
            assert max(map(abs, plain)) < radix and value(plain, radix) == result
            scaled = [p.s*x for x in plain[1:]+[-plain[0]]]
            carry = [nearest(x, radix) for x in scaled]
            restored = [x-radix*h+y for x, h, y in zip(scaled, carry, shift(carry), strict=True)]
            assert max(map(abs, restored)) < radix
            assert decode*value(restored, radix) % modulus == result
            stats["checkpoint pairs"] += 1


def main():
    rng = Random(20261222917)
    stats = Counter()
    words = ranges()
    scale_checks()
    physical_roots(rng, stats)
    for radix in (*RADICES, SQUARE):
        replay(radix, rng, words, stats)
    assert stats["bad root"] == stats["bad inclusive"] == stats["filtered planes"] == 688
    assert stats["connected squares"] == 144 and stats["missing local carry"] > 0
    print(dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable signed arithmetic checks")
    main()
