"""Binary theta traces, joined masks and private finite rows."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod
from random import Random

from primitive import multiply
from prime_norm_window_boundary_pairs import low_row, unit_power
from prime_norm_window_dissections import dilate, divide_series, polynomial, section, theta, transport


def xor(values):
    result = 0
    for x in values:
        result ^= x
    return result


def signed_counts(width):
    edge = isqrt(width)+1
    counts = Counter()
    for u in range(-edge, edge+1):
        for v in range(-edge, edge+1):
            level = 2*u*u+u+9*v*v-2*v
            if level < width:
                counts[level] += 1
    return polynomial((j for j, count in counts.items() if count % 2), width)


def pascal(values):
    """Involutive change from powers of 1+u to powers of u."""
    return [xor(value for j, value in enumerate(values) if j & k == k)
            for k in range(len(values))]


def convolve(left, right, mask):
    return [xor(multiply(left[k], right[i-k]) for k in range(i+1)
                if left[k] and right[i-k]) & mask
            for i in range(len(left))]


def compose(coeffs, argument, mask):
    """Split into even and odd powers, packing each child in the variable u²."""
    assert argument[0] == 0
    if len(coeffs) == 1:
        return coeffs
    squared = [dilate(a, 2, mask.bit_length()) for a in argument[:len(coeffs)//2]]
    even = compose(coeffs[::2], squared, mask)
    odd = compose(coeffs[1::2], squared, mask)
    expanded = [0]*len(coeffs)
    expanded[::2] = odd
    value = convolve(argument, expanded, mask)
    for k, a in enumerate(even):
        value[2*k] ^= a
    return value


def u_power(base, exponent, width):
    assert base[0] == 1
    step = len(base)
    result = [1]+[0]*(step-1)
    for j in range(step.bit_length()-1):
        power = 1 << j
        if exponent & power:
            factor = [0]*step
            for k in range(step//power):
                factor[k*power] = dilate(base[k], power, width)
            result = convolve(result, factor, (1 << width)-1)
    return result


def projected(source, step, width):
    return [dilate(section(source, step, r), step, width) << r for r in range(step)]


def normalized(source, step, width):
    return [divide_series(row, source, width) for row in projected(source, step, width)]


def solve_change(unary, rhs, width, stats):
    """Solve (1+v) A(v)^8 = rhs in the Hasse variable."""
    step = len(rhs)
    v = [0]*step
    precision = 1
    keep = max(1, step//8)
    while precision < step:
        value = compose(unary[:keep], v[:keep], (1 << width)-1)
        value.extend([0]*(step-keep))
        new = convolve(rhs, u_power(value, -8, width), (1 << width)-1)
        new[0] ^= 1
        assert v[:precision] == new[:precision]
        precision *= 8
        v = new
        stats["reversion rounds"] += 1
    value = compose(unary, v, (1 << width)-1)
    v[0] = 1
    assert convolve(v, u_power(value, 8, width), (1 << width)-1) == rhs
    return v, value


def permutation(rows, i):
    shifted = [0]*len(rows)
    for r in range(len(rows)):
        shifted[r] = rows[(r+(8*r+1)*i) % len(rows)]
    return shifted


def series_checks(width):
    stats = Counter()
    mask = (1 << width)-1
    tri = theta(1, width)
    e = polynomial((d*j*j for j in range(1, isqrt(width)+1) for d in (1, 3)), width)
    r_q = e ^ dilate(e, 2, width)
    powers = [1]
    for _ in range(1, width):
        powers.append(multiply(powers[-1], r_q) & mask)
    v = transport(tri, powers)
    z = unit_power(v, 1, 9, width)
    c = section(unit_power(3, -1, 3, 3*width), 3)
    c_q = xor(powers[j] for j in range(width) if c >> j & 1)
    u = multiply(c, unit_power(3, -1, 3, width)) & mask
    joint = multiply(z, u) & mask
    f = signed_counts(width)
    assert f == multiply(unit_power(tri, 17, 9, width), c_q) & mask
    odd = ((1 << width)-1)//3*2
    ell = multiply(3, divide_series(z & odd, z, width)) & mask
    x = 30
    assert ell ^ dilate(ell, 2, width) == x
    assert transport(divide_series(tri & odd, tri, width), powers) == ell
    stats["derivatives"] += width
    rng = Random(274)
    for step in (2, 4, 8, 16, 32):
        u_norm = pascal(normalized(u, step, width))
        c_norm = normalized(c_q, step, width)
        lhs = normalized(joint, step, width)
        native = normalized(f, step, width)
        tri_norm = normalized(tri, step, width)
        inv_tri = [transport(a, powers) for a in tri_norm]
        # The ratio x(R(1+w))/x(R) has no pole at R=0.
        rhs = pascal([divide_series(col >> 1, x >> 1, width)
                      for col in projected(x, step, width)])
        inv9 = pow(9, -1, step)
        multiplier = unit_power(3, 1-step, 1, width)
        half = normalized(joint, step//2, width)
        orbit, z_orbit = [], []
        for i in range(step):
            # Conjugation permutes the coefficients, with the power held fixed.
            g, value = solve_change(pascal(permutation(inv_tri, i)), rhs, width, stats)
            h = u_power(value, inv9, width)
            if i == 0:
                initial_g = g
                initial_h = h
            assert g == u_power(initial_g, 1+8*i, width)
            assert h == convolve(initial_h, u_power(initial_g, -i*inv9, width), mask)
            z_orbit.append(pascal(h))
            row = pascal(convolve(h, u_norm, mask))
            orbit.append(row)
            if i == 0:
                assert row == lhs
                assert z_orbit[0] == normalized(z, step, width)
            # The q-variable conjugate keeps the odd algebraic branch at zero.
            c_row = [c_norm[(j*(1+8*i)) % step] for j in range(step)]
            a_row = u_power(pascal(permutation(tri_norm, i)), 17*inv9, width)
            q_row = pascal(convolve(a_row, pascal(c_row), mask))
            for r, got in enumerate(q_row):
                index = (r+i*(8*r+17*inv9)) % step
                assert got == native[index]
                stats["native"] += 1
                stats["wrong residue"] += got != native[(r+i) % step]
                stats["wrong direction"] += got != native[(r-i*(8*r+17*inv9)) % step]
            stats["joint"] += step
        for r in range(step):
            assert xor(row[r] for row in orbit) == multiplier
            expected = multiply(half[r % (step//2)], unit_power(3, -step//2, 1, width)) & mask
            assert orbit[0][r] ^ orbit[step//2][r] == expected
            stats["wrong scale"] += expected != half[r % (step//2)]
            stats["traces"] += 1
        # Test actual binary masks of unshifted sections with Laurent powers cleared.
        for trial in range(12):
            subset = [j for j in range(step) if rng.randrange(2)]
            if trial == 0:
                subset += subset
            expected = multiply(polynomial((step-1-j for j in subset), width), multiplier) & mask
            traces = [xor(row[j] << (step-1-j) for j in subset) & mask for row in z_orbit]
            assert xor(traces) == expected
            stats["masks"] += 1
            stats["zero masks"] += expected == 0
    assert all(stats[k] for k in ("wrong direction", "wrong residue", "wrong scale", "zero masks"))
    print("tower", dict(stats))
    return z, u, joint

def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def contraction_checks(z, u, joint, width):
    stats = Counter()
    digits = unit_power(27, -1, 3, 3*width)
    assert section(digits, 3) == u
    for depth in (1, 2, 3, 4):
        step = 4**depth
        target = -2*pow(9, -1, step) % step
        height = (width-1-target)//step+1
        masks = {}
        for r in range(step):
            c, residue = divmod(3*(target-r), step)
            for offset, bit in enumerate(low_row(residue, depth)):
                if bit:
                    masks[c-offset] = masks.get(c-offset, 0) ^ (1 << r)
        if step % 9 == 4:
            assert set(masks) <= {-2, -1, 0, 1}
        value = wrong = 0
        for delta, selected in masks.items():
            low = xor(section(z, step, j) for j in range(step) if selected >> j & 1)
            high = polynomial((k for k in range(height) if 3*k+delta >= 0 and
                               digits >> (3*k+delta) & 1), height)
            value ^= multiply(low, high)
            wrong ^= multiply(low, u)
            stats["lanes"] += 1
        expected = section(joint, step, target)
        assert value & ((1 << height)-1) == expected
        stats["wrong carry"] += ((wrong ^ expected) & ((1 << height)-1)).bit_count()
        stats["joint coefficients"] += height
        stats["lane rank"] += rank(masks.values())
    assert stats["wrong carry"]
    print("contractions", dict(stats))


def finite_checks():
    stats = Counter()
    base, span = 1024, 8192
    source = signed_counts(base+span+8*32)
    rng = Random(812)
    for step in (2, 4, 8, 16, 32):
        offsets = [3+i*step for i in range(6)]
        rows = [(source >> (base+j)) & ((1 << span)-1) for j in offsets]
        columns = []
        for r in range(step):
            mask = (((1 << span)-1)//((1 << step)-1)) << r
            restricted = [row & mask for row in rows]
            seen = 0
            for row in restricted:
                seen |= row
            for j, row in enumerate(restricted):
                private = row
                for k, other in enumerate(restricted):
                    if k != j:
                        private &= ~other
                assert private
                stats["isolated hits"] += private.bit_count()
            columns.extend(restricted)
            stats["residues"] += 1
            assert seen
        assert rank(columns) == len(columns)
        stats["finite rank"] += len(columns)
        for trial in range(12):
            samples = [rng.randrange(len(rows)) for _ in range(7)]
            if trial == 0:
                samples += samples
            combined = xor(rows[j] for j in samples)
            parts = [xor(columns[r*len(rows)+j] for j in samples) for r in range(step)]
            assert xor(parts) == combined
            assert rank(parts) == (step if combined else 0)
            stats["finite masks"] += 1
    print("positive rows", dict(stats))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def combine(congruences):
    modulus = prod(m for _, m in congruences)
    value = 0
    for residue, m in congruences:
        other = modulus//m
        value += residue*other*pow(other, -1, m)
    return value % modulus, modulus


def witness_checks():
    stats = Counter()
    # Ranks on a miniature shift grid. One assigned prime removes the anchor's peers.
    wheel = [p for p in range(19, 128, 4) if prime(p)]
    stride = 16*prod(wheel)
    starts = [3, 19, 35]
    levels = [(s, s+stride*(i+16*u)) for s in starts for i in range(3) for u in range(2)]
    for anchor, t in levels:
        own = [p for p in wheel if all((v-t) % (p*p) for a, v in levels if a == anchor and v != t)]
        p0 = own[0]
        constraints = [(-pow(36, -1, p0), p0)]
        used = {p0}
        for a in starts:
            if a == anchor:
                continue
            gaps = [72*(v-t) for start, v in levels if start == a]
            for p in wheel:
                if p in used:
                    continue
                roots = [w for w in range(p) if (17*(1+36*w)**2+gaps[0]) % p == 0]
                if not roots:
                    stats["nonresidues"] += 1
                    continue
                choices = [roots[0]+i*p for i in range(p)]
                bad = [w for w in choices if any((17*(1+36*w)**2+g) % (p*p) == 0 for g in gaps)]
                assert 0 < len(bad) <= len(gaps) < p
                stats["broken lifts"] += len(bad)
                constraints.append((next(w for w in choices if w not in bad), p*p))
                used.add(p)
                break
            else:
                raise AssertionError("no admissible prime")
        for residue in range(16):
            w0 = next(w for w in range(16) if (17*(w+18*w*w)-t) % 16 == residue)
            w, period = combine([*constraints, (w0, 16)])
            if (1+36*w) % 17 == 0:
                w += period
            w += 17*period
            cofactor = 1+36*w
            shift = 17*(w+18*w*w)-t
            assert cofactor % 17 and shift % 16 == residue
            assert 72*(t+shift)+17 == 17*cofactor**2
            for _, rival in levels:
                if rival == t:
                    continue
                label = 72*(rival+shift)+17
                assert any(label % p == 0 and label % (p*p) for p in used)
                stats["rivals"] += 1
            stats["square witnesses"] += 1
    # Enumerate the exact Legendre moments on a small full CRT period.
    for primes, exponent in (((3, 7, 11), 6), ((7, 11, 19, 23), 4)):
        signs = [[0 if i == 0 else 1 if pow(i, (p-1)//2, p) == 1 else -1
                  for i in range(p)] for p in primes]
        size = prod(primes)
        moment = sum(sum(signs[j][x % p] for j, p in enumerate(primes))**exponent
                     for x in range(size))
        pairs = 15 if exponent == 6 else 3
        assert moment <= size*pairs*len(primes)**(exponent//2)
        stats["moment entries"] += size
    assert stats["nonresidues"] and stats["broken lifts"]
    print("witnesses", dict(stats))


def physical():
    a = 110730963
    chosen = wrong = None
    for p in range((1 << 24)+3, (1 << 24)+1024, 4):
        if not prime(p):
            continue
        delta = pow(2, a, p)
        distance = min(min(k*delta % p, -k*delta % p) for k in range(1, 256))
        if distance >= 32768 and chosen is None:
            chosen = p, delta, distance
        if distance < 32768 and wrong is None:
            wrong = p, delta, distance
        if chosen and wrong:
            break
    assert chosen and wrong
    # Conservative dyadic exponents for the simultaneous sixth and fourth moments.
    assert 16+2**17-23*2**16 < -1000000
    assert 6*16+6*25-256 <= 3*16
    assert 4*26+4*41-256 <= 2*26
    loss = 2**16*(Fraction(16*3**6, 2**48)+Fraction(4*3**4, 2**52))
    assert loss < Fraction(1, 2**18)
    assert Fraction(1, 25*179) > Fraction(1, 2**13)
    # Natural logs of the dyadic band endpoints are bracketed by 16, 18 and 27, 29.
    assert (2**24//4-3*3*2**13)//18 > 2**17+1
    assert (2**40//4)//29 > 2**26
    f_bits = a-1+6+25+50*223
    label_bits = a-1+7+50*223+82*32767
    assert f_bits+257 < 166096404-16 and label_bits+100 < 166096404
    print("wheel good and wrong", chosen, wrong)
    print("CRT bits", f_bits, label_bits, "matrix log floor", a-1+22, a-1+30)


if __name__ == "__main__":
    z, u, joint = series_checks(256)
    contraction_checks(z, u, joint, 256)
    finite_checks()
    witness_checks()
    physical()
