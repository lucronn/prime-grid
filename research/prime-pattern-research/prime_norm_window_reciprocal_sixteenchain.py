"""Reduced scalar round trips through three wide fields, signed fold and jitter."""

from collections import Counter
from math import isqrt
from random import Random

from prime_norm_window_reciprocal_sixteenfold import (
    B, H, MIN_M, U, convolve, corrected_rows, diagonal, local_fold,
    pieces, terminal, value,
)
from prime_norm_window_reciprocal_sixteenjitter import FIELDS, Q, recode, table


BASIS = tuple(Q//p * pow(Q//p, -1, p) for p in FIELDS)


def centered(residues):
    total = sum(r*b for r, b in zip(residues, BASIS, strict=True))
    return (total+Q//2) % Q-Q//2


def stages(p, size):
    """Subsample an exact 2^24 root, using independent radix-two butterflies."""
    full = 1 << 24
    assert full % size == 0 and (p-1) % full == 0
    for seed in range(2, 100):
        root = pow(seed, (p-1)//full, p)
        if pow(root, full//2, p) == p-1:
            break
    else:
        raise AssertionError("root missing")
    direct, inverse = [], []
    half = 1
    while half < size:
        step = full//(2*half)
        direct.append([pow(root, j*step, p) for j in range(half)])
        inverse.append([pow(root, -j*step, p) for j in range(half)])
        half *= 2
    return list(reversed(direct)), inverse, pow(size, -1, p)


def square_mod(row, size, p, plan, *, wrap=False):
    """Decimate in frequency, square in bit-reversed order, decimate in time."""
    forward, inverse, scale = plan
    a = [x % p for x in row]+[0]*(size-len(row))
    for roots in forward:
        h = len(roots)
        for block in range(0, size, 2*h):
            for j, w in enumerate(roots, block):
                x, y = a[j], a[j+h]
                total = x+y
                if wrap:
                    total &= 0xffff_ffff
                a[j] = total % p
                a[j+h] = (x-y)*w % p
    a = [x*x % p for x in a]
    for roots in inverse:
        h = len(roots)
        for block in range(0, size, 2*h):
            for j, w in enumerate(roots, block):
                x, y = a[j], a[j+h]*w % p
                a[j], a[j+h] = (x+y) % p, (x-y) % p
    return [x*scale % p for x in a]


def step(row, m, u, factor, theta, plans, stats, *, faults=False):
    size = 1 << (4*m).bit_length()
    assert len(row) == 2*m+1 and 4*m+1 < size
    fields = [square_mod(row, size, p, plans[p]) for p in FIELDS]
    assert all(not any(a[4*m+1:]) for a in fields)
    raw = [centered(r) for r in zip(*fields)][:4*m+1]
    assert raw == convolve(row, row)
    assert raw[0] == row[0]**2 and raw[-1] == row[-1]**2
    assert value(raw) == value(row)**2
    y, _, top = corrected_rows(raw, m, u, factor)
    parts = [(0, 0, 0)]*2+[pieces(t) for t in y[:2*m]]
    diags = [diagonal(parts, j) for j in range(2, 2*m+2)]
    signed, new, _ = recode(diags, top, theta)
    assert signed == local_fold(raw, m, u, factor)
    assert new[0] == (diags[0]+theta[0]) % B-theta[0]
    assert new[-1] == top+(diags[-1]+theta[-1])//B-(diags[-1]+H)//B
    stats["steps"] += 1
    stats["coefficients"] += len(raw)
    stats["negative coefficients"] += sum(x < 0 for x in raw)
    stats["nonzero input tops"] += row[-1] != 0
    stats["changed output tops"] += new[-1] != signed[-1]
    if faults:
        assert raw[-1] > 0
        raw[-1] = 0
        wrong = local_fold(raw, m, u, factor)
        length = 16*B**m
        assert (value(wrong)-value(new)) % (length**2+u*length+1)
        stats["dropped top faults"] += 1
        for p, expected in zip(FIELDS, fields):
            assert square_mod(row, size, p, plans[p], wrap=True) != expected
            stats["wrapped sum faults"] += 1
    return new


def check(row, x, scale, modulus, stats):
    assert (value(row)-scale*x) % modulus == 0
    for sign in (-1, 1):
        hit = x == sign % modulus
        assert terminal(row, sign) == hit
        if hit:
            stats[f"terminal {sign:+d}"] += 1


def replay():
    rng = Random(166_096_424)
    stats = Counter()
    radius = Q//2
    for sign in (-1, 1):
        for x in (0, 1, radius-1, radius):
            assert centered([sign*x % p for p in FIELDS]) == sign*x
        assert centered([sign*(radius+1) % p for p in FIELDS]) == -sign*radius
    for m in (MIN_M, 32, 65, 257):
        size = 1 << (4*m).bit_length()
        plans = {p: stages(p, size) for p in FIELDS}
        theta = table(rng, m)
        length = 16*B**m
        scale = length//16**4
        for u, base in ((3, 3), (U, 6)):
            modulus = length**2+u*length+1
            diags = [rng.randrange(-H, H) for _ in theta]
            diags[0] = B-theta[0] if theta[0] > H else -theta[0]
            diags[-1], top = (H-1, 127) if theta[-1] > H else (-H, -128)
            signed, row, _ = recode(diags, top, theta)
            assert row[-1] in (-129, 128) and signed[-1] != row[-1]
            stats[f"initial top {row[-1]}"] += 1
            initial = value(signed)*pow(scale, -1, modulus) % modulus
            exponent = 0
            for j, bit in enumerate("01101" if m < 257 else "01", 1):
                factor = base if bit == "1" else 1
                row = step(row, m, u, factor, theta, plans, stats, faults=j == 1)
                exponent = 2*exponent+int(bit)
                expected = pow(initial, 2**j, modulus)*pow(base, exponent, modulus)
                check(row, expected % modulus, scale, modulus, stats)

        # For u=3, N=(L+1)^2+L. Two actual squares must give -1 and then +1.
        modulus = length**2+3*length+1
        root = isqrt(length)
        assert root**2 == length
        x = (length+1)*pow(root, -1, modulus) % modulus
        seed = (length+1)*root//16**4
        diags = [(seed >> (40*j)) % B for j in range(2*m)]
        _, row, _ = recode(diags, 0, theta)
        assert (value(row)-scale*x) % modulus == 0
        for exponent in (2, 4):
            row = step(row, m, 3, 1, theta, plans, stats)
            check(row, pow(x, exponent, modulus), scale, modulus, stats)
    assert stats["terminal -1"] == stats["terminal +1"] == 4
    assert stats["changed output tops"] and stats["negative coefficients"]
    assert stats["initial top -129"] and stats["initial top 128"]
    print("16M reduced integrated replay", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay()
