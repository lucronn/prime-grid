"""A two-digit Proth target and a bound on one further sparse lift."""
from collections import Counter
from functools import lru_cache
from math import gcd, lcm
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly
from gmpy2 import powmod

import grid_affine_word_shifts as grid


@lru_cache(None)
def orientation(d, t3):
    """The formula needs d >= 8, 4 | t and 3 coprime to t."""
    if d < 8 or d & (d-1) or t3 not in (1, 2):
        raise ValueError("Unsupported degree or residue")
    m = 4*d
    h = (pow(3, d, m*m)-1)//m
    assert h % 4 == 1
    return (d-h+2*d*(t3 == 1)) % m


def digit_pair(size, base, shift):
    """Return the two (zero-based position, signed digit) pairs for the grid."""
    d = gcd(size, shift)
    if size & (size-1) or not 0 < shift <= size//2 or base < 4:
        raise ValueError("Use a positive dyadic size and shift through half the size")
    width = size//(2*d)
    w = shift//d
    twos = (base & -base).bit_length()-1
    if not twos or width*twos+(w-1)//2 < 2:
        raise ValueError("The lift needs an even base and t divisible by four")
    t3 = pow(base, width, 3)*pow(2, (w-1)//2, 3) % 3
    j = orientation(d, t3)
    a = (j-1)//2+d//4
    first = (2*a+1)*width
    scale = base if 2*shift == size else base//2
    pair = []
    for pos, sign in ((first, 1), (first+size//2, -1)):
        wraps, i = divmod(pos, size)
        assert i > 0 and (i*shift) % size == size//2
        pair.append((i-1, (-1)**wraps*scale*sign))
    return tuple(sorted(pair))


def matches_digits(state, base, shift):
    """Recognize the prescribed residue in the native balanced output of a Proth chain."""
    if state.ndim != 1 or state.dtype != np.int32:
        raise ValueError("Use one signed int32 digit vector")
    expected = 2
    for i, v in digit_pair(len(state), base, shift):
        # At a tie, replacing +r/2 by -r/2 adds one to the next digit.
        if state[i] == v and state[i+1] == 0:
            continue
        if state[i] != -v or state[i+1] != (1 if v > 0 else -1):
            return False
        expected += 1
    return np.count_nonzero(state) == expected


def field_orientations():
    """Compute both residue symbols directly in each of the two fields over 3."""
    z = nmod_poly([0, 1], 3)
    total = 0
    for r in range(3, 10):
        d = 1 << r
        m = 4*d
        h = (3**d-1)//m
        for sign in (1, -1):
            poly = z**d-sign*z**(d//2)-1
            inverse = pow(z, m-1, poly)
            assert pow(z, 2*d, poly) == 2 and (z*inverse) % poly == 1
            delta = (z**(d//2)+pow(inverse, d//2, poly)) % poly
            assert delta**2 % poly == 2
            for t3 in (1, 2):
                numerator = pow((1-t3*delta*inverse) % poly, h, poly)
                denominator = pow((1-t3*delta*z) % poly, h, poly)
                j = orientation(d, t3)
                assert numerator == (denominator*pow(z, j, poly)) % poly
                total += 1
    print("Characteristic-three symbol comparisons", total)


def exact_tests():
    cases = [(d, v << e) for d in (8, 16, 32, 64) for e in range(2, 13)
             for v in range(1, 32, 2) if v % 3 and v*v < 2 << (2*e)
             and ((2*(v << e)**2)**d).bit_length() <= 600]
    cases.extend([(32, 1408), (32, 22400), (32, 1792), (32, 79616), (64, 1984)])
    primes = small_valuation = 0
    for d, t in cases:
        m = 4*d
        r = 2*t*t
        n = r**d+1
        assert t % 4 == 0 and t % 3 and r//(r & -r) < (r & -r)
        x = r**(d//4)
        root = t*(x-x**3) % n
        assert root**2 % n == r and pow(root, 2*d, n) == n-1
        target = pow(root, orientation(d, t % 3), n)
        prime = bool(fmpz(n).is_prime())
        assert prime == (powmod(3, (n-1)//m, n) == target)
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        primes += prime
        if (t & -t).bit_length()-1 < m.bit_length():
            small_valuation += prime
    # At d=4, x^(d/2) changes sign in the finite-field argument.
    d, t = 4, 20
    r = 2*t*t
    n = r**d+1
    assert fmpz(n).is_prime()
    root = t*(r-r**3) % n
    assert pow(3, (n-1)//16, n) == pow(root, 7, n) != pow(root, 15, n)
    print("Reduced inputs, proven primes, primes below naive dyadic threshold",
          len(cases), primes, small_valuation)


def sparse_controls():
    """Test integer synthesis, tie encodings, and the coefficient norm estimate."""
    rng = Random(2310)
    layouts = ties = bounds = primes = 0
    for size, shift in ((16, 8), (64, 32), (128, 32), (128, 64), (256, 96)):
        d = gcd(size, shift)
        for base in (40, 1408, 1792, 1984):
            radices = grid.radices(size, base, shift)
            places = [1]
            for r in radices:
                places.append(places[-1]*r)
            n = places[-1]+1
            t = base**(size//(2*d)) << ((shift//d-1)//2)
            r = 2*t*t
            x = r**(d//4)
            root = t*(x-x**3) % n
            j = orientation(d, t % 3)
            target = pow(root, j, n)
            pair = digit_pair(size, base, shift)
            assert pair[1][0]-pair[0][0] == size//2
            if size == 16:
                assert pair[1][0]+1 == size-1
            total = sum(v*places[i] for i, v in pair)
            assert total % n == target and 2*abs(total) < n
            for choice in range(4):
                digits = [0]*size
                for idx, (i, v) in enumerate(pair):
                    assert radices[i] == 2*abs(v)
                    if choice >> idx & 1:
                        digits[i], digits[i+1] = -v, 1 if v > 0 else -1
                    else:
                        digits[i] = v
                assert sum(v*w for v, w in zip(digits, places)) == total
                state = np.array(digits, dtype=np.int32)
                assert matches_digits(state, base, shift)
                assert not matches_digits(-state, base, shift)
                for i in (0, size-1, pair[0][0], pair[0][0]+1):
                    state[i] += 1
                    assert not matches_digits(state, base, shift)
                    state[i] -= 1
                ties += 1
            layouts += 1
            if (size, shift) in ((64, 32), (128, 64)):
                prime = bool(fmpz(n).is_prime())
                odd = base//(base & -base)
                common = lcm(5, 11, 7, 31)
                assert common % odd == 0
                multiple = common//odd
                assert pow(multiple, size, 4*d) == 1
                for factor in (1, multiple**size):
                    assert (powmod(3, ((n-1)//(4*d))*factor, n) == target) == prime
                primes += prime

            def weight(index):
                return (shift*index+size-1)//size

            for _ in range(8):
                p, q = [{i: rng.choice([-1, 1]) for i in rng.sample(range(size), 11)}
                        for _ in range(2)]
                pv, qv = [sum(places[i]*value for i, value in seq.items()) for seq in (p, q)]
                coeffs = [0]*size
                for seq, terms in ((p, [(0, 2)]), (q, [(i+1, -v//abs(v)) for i, v in pair])):
                    for offset, sign in terms:
                        for a, ca in seq.items():
                            for b, cb in seq.items():
                                index = offset+a+b
                                wraps, i = divmod(index, size)
                                power = weight(a)+weight(b)+weight(offset)-weight(index)
                                coeffs[i] += sign*ca*cb*(-1)**wraps*(1 << power)
                lifted = sum(a*b for a, b in zip(coeffs, places))
                assert (lifted-2*(pv*pv-target*qv*qv)) % n == 0
                assert max(map(abs, coeffs)) <= 4*len(p)+4*2**.5*len(q)
                bounds += 1
    print("Layouts, tie encodings, coefficient controls, shared-power prime cases",
          layouts, ties, bounds, primes)


def native_chains():
    """Compute the short power from 3 and compare with direct modular arithmetic."""
    import grid_affine_word_split as split

    labels = [(64, 32, b) for b in (40, 56, 1408, 1792, 22400, 79616)]
    labels += [(128, s, b) for s in (32, 64) for b in (40, 1984)]
    checks = saved = primes = 0
    with TemporaryDirectory() as tmp:
        library = split.compile_square(tmp)
        for size, shift, base in labels:
            n = (base**size << shift)+1
            m = 4*gcd(size, shift)
            exponent = (n-1)//m
            schedule = [3 if bit == "1" else 1 for bit in bin(exponent)[3:]]
            state = np.zeros(size, dtype=np.int32)
            state[0] = 3
            split.chain(library, state, base, shift, schedule)
            residue = grid.value(state, grid.radices(size, base, shift)) % n
            assert residue == powmod(3, exponent, n)
            prime = bool(fmpz(n).is_prime())
            assert matches_digits(state, base, shift) == prime
            checks += len(schedule)
            saved += ((n-1)//2).bit_length()-1-len(schedule)
            primes += prime
    print("Short native chains, steps, saved, primes", len(labels), checks, saved, primes)


def grid_controls():
    rows = tuple(grid.bases())
    odd_lcm = lcm(*(b//(b & -b) for b in rows))
    for base in rows:
        h = (base & -base).bit_length()-1
        assert h >= 10 and base % 3
        assert pow(odd_lcm//(base >> h), grid.SIZE, 1 << 25) == 1
    assert (min(rows), max(rows)) == (913408, 1046528)
    count = Counter()
    for k in range(2, grid.COUNT+1, 2):
        shift = grid.STEP*k
        d = gcd(shift, grid.SIZE)
        count[d.bit_length()-1] += 1
        first = digit_pair(grid.SIZE, min(rows), shift)
        assert first[1][0]-first[0][0] == grid.SIZE//2
        if k < grid.COUNT:
            assert grid.SIZE//(2*d) % 2 == 0
    slots = 94_586
    for n in (slots, slots+1):
        assert ((min(rows)-4*n)**2 > 32*n*n) == (n == slots)
    print("All even columns, savings range, digit limit", sum(count.values()),
          min(count)+1, max(count)+1, slots)
    for base, k in ((913408, 2), (923648, 218818), (1046528, grid.COUNT)):
        print("Base, column, signed target", base, k, digit_pair(grid.SIZE, base, grid.STEP*k))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    field_orientations()
    exact_tests()
    sparse_controls()
    native_chains()
    grid_controls()
    print("CPU seconds", round(process_time()-start, 4))
