"""Exact small GFN checks for partial products, carry bounds and equivalent lifts."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import asin, factorial, pi, sin

import numpy as np
from flint import fmpz

from gfn_rational_axis import tame
from structure import primes_through


def digits(x, base, n):
    if x == base**n:
        return [0]*(n-1)+[base]
    word = []
    for _ in range(n):
        x, d = divmod(x, base)
        word.append(d)
    assert not x
    return word


def value(word, base):
    total = 0
    for d in reversed(word):
        total = total*base+d
    return total


def folded(left, right):
    n = len(left)
    result = [0]*n
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            if i+j < n:
                result[i+j] += x*y
            else:
                result[i+j-n] -= x*y
    return result


def tap(word, i):
    n = len(word)
    return sum(x * word[(i-j) % n] * (1 if j <= i else -1) for j, x in enumerate(word))


def centered(x, modulus):
    return (x+modulus//2) % modulus - modulus//2


def linear_product(left, right, base, modulus):
    shift = value(right, base) % modulus
    wrap = (pow(base, len(left), modulus)+1) % modulus
    total = 0
    for x, y in zip(left, reversed(right), strict=True):
        total = (total+x*shift) % modulus
        shift = (base*shift-wrap*y) % modulus
    return total


def square_parts(word, base, modulus):
    half = len(word)//2
    high = cross = 0
    for i in range(half):
        cross = (cross+word[i]*high) % modulus
        high = (base*high+word[-1-i]) % modulus
    return value(word, base) % modulus, high, 2*cross % modulus


def square(word, base, modulus, root=None):
    x, high, cross = square_parts(word, base, modulus)
    wrap = (pow(base, len(word), modulus)+1) % modulus
    if root is None:
        return (x*x-wrap*(high*high+cross)) % modulus
    assert (root**2-wrap) % modulus == 0
    return ((x-root*high)*(x+root*high)-wrap*cross) % modulus


def gate(top, radius, base, low, modulus):
    unit = base**2
    assert 2*radius < unit
    k = (top+unit//2)//unit
    return abs(top-k*unit) <= radius and (low-k) % modulus == 0


def controls():
    stats = Counter()
    for n, stop in ((2, 40), (4, 10)):
        for base in range(8, stop+1, 2):
            if base % 3 == 0:
                continue
            size = base**n+1
            q = base-1
            for word in product(range(base), repeat=n):
                stats["words"] += 1
                x = value(word, base)
                coeff = folded(word, word)
                full = value(coeff, base)
                assert (full-x*x) % size == 0
                assert all(tap(word, i) == coeff[i] for i in range(n))
                assert square(word, base, q) == full % q
                assert linear_product(word, word, base, q) == full % q
                _, high, _ = square_parts(word, base, q)
                stats["drop middle"] += size*high**2 % q != 0
                stats["wrong wrap"] += (x*x-full) % q != 0
                for a in (1, 3):
                    radius = a*n*(base-1)+2
                    genuine = a*x*x % size
                    for kind, out in (("true", digits(genuine, base, n)),
                                      ("changed", digits((genuine+1) % size, base, n)),
                                      ("monomial", [0]*(n-1)+[-1])):
                        result = [a*t-y for t, y in zip(coeff, out, strict=True)]
                        truth = value(result, base)
                        assert (truth % size == 0) == (genuine == value(out, base) % size)
                        if 2*radius >= base**2:
                            stats["small radix"] += 1
                            continue
                        stats["gate", kind] += 1
                        top = base*result[-1]+result[-2]
                        assert abs(truth*base**2-top*size) <= radius*size
                        k = (top+base**2//2)//base**2
                        if truth % size == 0:
                            assert k*size == truth
                        for width in (1, 2):
                            mod = base**width
                            low = value(result[:width], base)
                            passed = gate(top, radius, base, low, mod)
                            wrap = centered(base**2*low-top, base**2*mod)
                            assert passed == (abs(wrap) <= radius)
                            assert passed or truth % size
                            stats["passed", kind, width] += passed
                        small = (a*square(word, base, q)-value(out, base)) % q
                        assert small == truth % q
                        if truth % size == 0:
                            assert (small-k*size) % q == 0
    print("Small words", dict(stats))


def determinant(rows, q):
    result = 1
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i] % q), None)
        if pivot is None:
            return 0
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            result = -result
        result *= rows[i][i]
        inv = pow(rows[i][i], -1, q)
        for j in range(i+1, len(rows)):
            scale = rows[j][i]*inv % q
            rows[j] = [(x-scale*y) % q for x, y in zip(rows[j], rows[i], strict=True)]
    return result % q


def matrix_controls():
    stats = Counter()
    for n, b, q in product(range(2, 17, 2), (8, 10, 14), primes_through(43)[1:]):
        size = b**n+1
        row = [b**i for i in range(n)]
        row += [-x for x in row]
        det = determinant([row[i:i+n] for i in range(n)], q)
        assert det == (-1)**(n//2) * pow(size, n-1, q) % q
        root = next((z for z in range(q) if (z*z-size) % q == 0), None)
        arm = "singular" if det == 0 else "split" if root else "nonsplit"
        stats[arm] += 1
        word = [((q+3)*i*i+5) % b - b//2 for i in range(n)]
        other = [2*i-b for i in range(n)]
        assert linear_product(word, other, b, q) == value(folded(word, other), b) % q
        expected = value(folded(word, word), b) % q
        assert square(word, b, q) == expected
        if root is not None:
            assert square(word, b, q, root) == expected
    print("Gram and products", stats)


def endpoints():
    stats = Counter()
    for length, stop in ((8, 128), (16, 64), (32, 32)):
        for base in range(2, stop+1, 2):
            if base % 3:
                size = base**length+1
                exponent = (size-1)//(4*length)
                x = pow(3, exponent, size)
                word = digits(x, base, length)
                code = tame(3, base % 3, length.bit_length())[0]
                j = -code % (2*length)
                sign = 1 if j < length else -1
                target = sign*base**(j % length)
                prime = bool(fmpz(size).is_prime())
                hit = (x*x-target) % size == 0
                assert hit or not prime
                stats["prime" if prime else "composite"] += 1
                stats["true hit"] += hit
                radius = length*base**2//(base-1)+2
                partial = 0
                for width in range(1, 5):
                    index = length-width
                    c = tap(word, index) - sign*(index == j % length)
                    partial = base*partial+c
                    passed = abs(centered(partial, base**width)) <= radius
                    assert passed or not hit
                    if not prime:
                        stats["rejected", width] += not passed
                if 2*radius < base**2:
                    stats["two unique"] += 1
                    z = (x*x-target) % size
                    top = base*tap(word, length-1)+tap(word, length-2)
                    if j % length >= length-2:
                        top -= sign*base**(j % length-length+2)
                    k = (top+base**2//2)//base**2
                    q = base+1
                    passed = abs(top-k*base**2) <= radius and (square(word, base, q)-target-k*size) % q == 0
                    assert passed or z
                    stats["checksum rejects"] += not passed
    print("True endpoint checks", dict(stats))


def lift_spectrum():
    stats = Counter()
    for length in (64, 128, 256, 512, 1024):
        base = 1 << 15
        j = np.arange(length)
        twist = np.exp(-1j*pi*j/length)
        roots = np.exp(-1j*pi*(2*j+1)/length)
        for word in (j*0, (j+1)*7919 % base, (j*j+7)*673 % base,
                     np.where(j == length-1, base, 0), np.full(length, base//2)):
            middle = word-(base-1)/2
            middle = middle.astype(float)
            middle[0] -= 1
            center = np.fft.fft(middle*twist)
            best = np.argmax(abs(center))
            main = roots[best]
            phase = np.angle(center[best]/(base-main))
            signs = np.where(np.cos(j*np.angle(main)-phase) >= 0, 1, -1)
            wave = np.fft.fft(signs*twist)
            assert abs(abs(wave[best])-1/np.sin(pi/(2*length))) < 1e-7
            others = np.delete(abs(wave), (best, length-1-best))
            assert max(others) <= 1/np.sin(3*pi/(2*length))+1e-7
            flags = (1-signs)//2
            flags[0] = 0
            if word[-1] == base:
                flags[-1] = 1
            lift = word-base*flags+np.roll(flags, 1)
            lift[0] -= 2*flags[-1]
            assert abs(lift).max() <= base
            assert (value(lift.tolist(), base)-value(word.tolist(), base)) % (base**length+1) == 0
            spectrum = abs(np.fft.fft(lift*twist))
            second = np.delete(spectrum, (best, length-1-best))
            assert max(second) < .85*spectrum[best]
            stats["spectra"] += 1
            stats["other modes"] += len(second)
            # Canonical rotations use x-1, hence digits strictly below B.
            if word[-1] == base:
                word = np.full(length, base-1)
            gap = canonical_gap(word, base)
            assert gap > .02*base
            stats["rotation gaps"] += 1
    print("Square-wave controls", stats)


def canonical_gap(word, base):
    """Select a rotation by first and most threatening other harmonic."""
    n = len(word)
    j = np.arange(n)
    twist = np.exp(1j*pi*j/n)
    h = np.full(n, (base-1)/2)
    h[0] += 1
    center = np.fft.ifft((word-(base-1)/2)*twist)[:n//2]*n
    mean = np.fft.ifft(h*twist)[:n//2]*n
    threat = 1+np.argmax(abs(center[1:])+abs(mean[1:]))
    indices = np.arange(2*n)
    shifts = np.exp(1j*pi*indices/n)
    good = (shifts*center[0]*mean[0].conjugate()).real >= 0
    angles = np.angle(center[threat]*mean[threat].conjugate())
    scores = np.cos((2*threat+1)*pi*indices/n+angles)
    rotation = indices[good][np.argmin(scores[good])]
    spectrum = abs(mean+center*np.exp(1j*pi*(2*j[:n//2]+1)*rotation/n))
    return spectrum[0]-max(spectrum[1:])


def rotation_controls():
    counts = Counter()
    length = 8
    j = np.arange(length)
    twist = np.exp(-1j*pi*j/length)
    evaluation = np.exp(-1j*pi*np.outer(j, 2*j[:length//2]+1)/length)
    for base in (2, 4):
        for start in range(0, base**length, 256):
            xs = np.arange(start, start+256)
            word = (xs[:, None]//base**j) % base
            best = np.full(256, -np.inf)
            ordinary = np.full(256, -np.inf)
            ordinary_first = np.zeros(256, dtype=int)
            compatible = np.zeros(256, dtype=int)
            for r in range(2*length):
                rep = word.copy()
                rep[:, 0] += 1
                assert np.all(rep @ (base**j) == (xs+1)*pow(base, r, base**length+1) % (base**length+1))
                amp = abs(np.fft.fft(rep*twist, axis=1))[:, :length//2]
                assert abs(amp-abs(rep @ evaluation)).max() < 1e-10
                best = np.maximum(best, amp[:, 0]-amp[:, 1:].max(axis=1))
                valid = rep[:, 0] < base
                compatible += valid
                ordinary_first += valid & (amp[:, 0]-amp[:, 1:].max(axis=1) > .02*base)
                ordered = np.sort(amp, axis=1)
                gap = ordered[:, -1]-ordered[:, -2]
                ordinary[valid] = np.maximum(ordinary[valid], gap[valid])
                word = np.roll(word, 1, axis=1)
                word[:, 0] = base-1-word[:, 0]
            assert min(compatible) >= length
            counts[base, "few ordinary first"] += int((ordinary_first <= .006*length).sum())
            counts[base, "ordinary at most .02B"] += int((ordinary <= .02*base).sum())
            counts[base, "ordinary ties"] += int((ordinary <= 1e-10).sum())
            counts[base, "at most .02B"] += int((best <= .02*base).sum())
            counts[base, "words"] += len(xs)
    points = np.arange(128)*2*pi/128
    for i, j in ((3, 5), (3, 7), (3, 9), (5, 7), (5, 9), (7, 9)):
        for a, b in product(range(8), repeat=2):
            x = np.cos((i+j)*points/2+a*pi/8)**2
            y = np.cos((j-i)*points/2+b*pi/8)**2
            assert abs(np.mean((x-y)**2)-.25) < 1e-12
            assert np.mean((x-y)**2*(x+y)) < 9/32+1e-12
            assert np.sqrt(x*y).mean() <= 4/9+1e-12
            counts["angle pairs"] += 1
    print("Canonical controls", counts)


def arc_controls():
    """Check the truncation and each geometric sum on small dyadic grids."""
    counts = Counter()
    u = .17
    for n in (64, 128, 256):
        theta = np.arange(2*n)*pi/n
        for ell in range(3, n, 2):
            inverse = pow(ell, -1, 2*n)
            m = min(inverse, 2*n-inverse)
            assert m >= 3 and m*ell >= 2*n-1
            for a, b in product(range(4), repeat=2):
                z = np.cos(theta+a*pi/7)
                y = np.cos(ell*theta+b*pi/9)
                mask = abs(y) > u
                missing = np.mean(~mask)
                assert missing <= 2*asin(u)/pi+2/n
                first = abs(np.mean(z*np.sign(y)*mask))
                other = abs(np.mean(y*np.sign(z)))
                assert first <= 1/(n*sin(m*pi/(2*n)))+1e-12
                assert other <= 1/(n*sin(ell*pi/(2*n)))+1e-12
                loss = 2*np.mean((abs(z)+abs(y))*mask*(z*y < 0))
                lower = 2/(n*np.tan(pi/(2*n)))-(1+2*u)*missing-first-other
                assert loss+1e-12 >= lower
                bound = 8/9 if min(m, ell) <= 5 else 1
                assert np.mean(abs(z-y)) <= bound+1e-12
                counts["low pair" if bound < 1 else "high pair"] += 1
    n = 1 << 23
    assert .171-.171**3/6 > u and 2*.171/pi+2/n < .109
    for d, corr, bound in ((3, .213, 8/9), (7, .092, 1)):
        assert 1/(n*sin(d*pi/(2*n)))+1/4096 < corr
        assert 1.273-1.34*.109-corr-bound-2/n > 4*.006
    print("Arc tests", counts)


def successful_roots():
    stats = Counter()
    for n in (4, 8, 16):
        for base in (4, 8, 10, 16):
            size = base**n+1
            if not fmpz(size).is_prime():
                continue
            # Every rotation of 1 is a genuine root of unity at depth log2(2n).
            for j in range(2*n):
                x = pow(base, j, size)
                word = digits(x, base, n)
                flags = [0]+[1]*(n-1)
                lifted = [word[0]-1]+[word[i]-base+flags[i-1] for i in range(1, n)]
                assert value(lifted, base) % size == x
                for tag, data in (("ordinary", word), ("lifted", lifted)):
                    powered = data
                    for _ in range((2*n).bit_length()-1):
                        powered = folded(powered, powered)
                    powered[0] -= 1
                    k, rem = divmod(value(powered, base), size)
                    assert rem == 0
                    carries = []
                    for c in powered:
                        k, rem = divmod(c-k, base) if not carries else divmod(c+k, base)
                        assert not rem
                        carries.append(k)
                    assert k*size == value(powered, base)
                    stats[tag, "all large"] += min(map(abs, carries)) > size
                    stats[tag, "all zero"] += max(map(abs, carries)) == 0
                stats["roots"] += 1
    print("Genuine small roots", dict(stats))


def margins():
    n = 1 << 23
    b = 1 << 39
    assert Fraction(n*(b-1)+1, b**2) < Fraction(1, 1 << 16)
    # sin(x) >= x - x^3/6, cos(x) >= 1 - x^2/2 on this interval.
    x = Fraction(314159, 200000*n)
    y = Fraction(314160, 200000*n)
    loss = Fraction(34*(b+1), n*b)
    first = (1-y*y/2)*(1-Fraction(1, b))/(2*n*y)-loss
    other = (1+Fraction(1, b))/(2*n*(3*x-(3*y)**3/6))+loss
    assert first > Fraction(317, 1000) and other < Fraction(108, 1000)
    assert 4*(501+108) < 3*(501+317)
    assert 32**2 * 8 * 4 < n and n > 34*128*4
    assert 2**201 * factorial(31) * Fraction(4, n)**32 < Fraction(1, 1 << 25)
    assert Fraction(1 << 22, (2*n)**32) > Fraction(1, 1 << 750)
    assert (Fraction(3, 4)**4) < Fraction(1, 2)
    assert 12*30**6 * 3**5 * 7 < 4 * (1 << 42)
    assert (1 << 160)*203*16 < 1 << 201
    assert Fraction(1, 8)-Fraction(210, 1000)**2 < Fraction(285, 1000)**2
    assert Fraction(210+253, 1000) > Fraction(4, 9)
    assert Fraction(64, 100)*Fraction(213, 1000)+Fraction(36, 100) < Fraction(1, 2)
    assert 2**160 * 203 * 100*n < 1 << 201
    assert 2**160 * 302 * 100*n**5 < 1 << 300
    compatible = 318*n//1000
    survivors = (4*compatible-n-3)//6
    assert survivors > 45*n//1000
    for threshold in (8400, 4, 1):
        survivors = (survivors*(survivors-1)+2*n-3)//(2*n-2)
        assert survivors >= threshold
    print("Physical margins passed")


if __name__ == "__main__":
    controls()
    matrix_controls()
    endpoints()
    lift_spectrum()
    rotation_controls()
    arc_controls()
    successful_roots()
    margins()
