"""Rank barriers for digit splits of the signed Dirichlet log trace."""

from itertools import combinations
from time import process_time

import numpy as np
from flint import ctx, dirichlet_char, fmpz

from proth_cm58wraplogtrace import M, kernel, unit_grid


def limits():
    assert 3**200 < 2**317 and M+2 < 1 << 29 and 28*M+6 < 1 << 34
    arbitrary = (317*M+799)//800
    contiguous = (M+3)//4
    for b, h, c, s in ((9*M//20, (M+19)//20, arbitrary, 1),
                        (93*M//200, 11*M//160-40, arbitrary, 1),
                        (5*M//12, M//6-40, contiguous, 1),
                        (9*M//20, M//5-40, contiguous, 2)):
        supply_margin = b-4-b.bit_length()-c-h
        dominance_margin = s*(M-2*b-1)-h-33
        assert supply_margin >= 0 and dominance_margin > 0
        print("Prime bound, matching exponent, supply and dominance margins, rank exponent",
              b, h, supply_margin, dominance_margin, h//2)
        if c == contiguous:
            print("Contiguous frequency rank exponent up to s=28", h//2-34)


def prime_powers(q):
    for p in range(5, q//2, 2):
        if not fmpz(p).is_prime():
            continue
        u, a = p, 1
        while u < q//2:
            yield u, a
            u *= p
            a += 1


def splits(m):
    """Use integer bounds for all matrix entries after multiplying by Q^2."""
    q = 1 << m
    y = 1 << (9*m//20)
    n = q//4
    powers = dict(prime_powers(q))
    atoms = []
    upper = []
    u = 1
    for i in range(n):
        r = min(u, q-u)
        if r <= y and powers.get(r) == 1:
            atoms.append((r, i))
        upper.append(9 + ((q*q+r*r-1)//(r*r) if r in powers else 0))
        u = (5*u) % q
    atoms.sort()
    sizes = []
    for bits in combinations(range(m-2), (m-2)//2):
        mask = sum(1 << j for j in bits)
        if m % 2 == 0 and not mask & 1:
            continue  # Transposes give the same rank.
        left, right = set(), set()
        matched = []
        for p, i in atoms:
            a, b = i & mask, i & ~mask
            if a not in left and b not in right:
                left.add(a)
                right.add(b)
                matched.append((a, b, p))
        sizes.append(len(matched))
        for a, b, p in matched:
            diagonal = (q*q//(p*p)-9)**2
            others = sum(upper[a | d]*upper[c | b] for c, d, r in matched if p != r)
            assert diagonal > others
    print("m, splits, min and max matching, certified rows", m, len(sizes),
          min(sizes), max(sizes), sum(sizes))
    return len(sizes), sum(sizes)


def characters(grid, logs):
    """Independently identify the two fixed character bits and the odd cyclic frequencies."""
    n = grid.shape[-1]//2
    odd_length = len(grid)
    modulus = 12*n*odd_length
    generator = int(grid[0, 0, 1])
    sign = int(grid[0, 1, 0])
    odd_generator = int(grid[1, 0, 0])
    roots = np.exp(1j*np.pi*(2*np.arange(n)+1)/n)
    odd_roots = np.exp(2j*np.pi*np.arange(odd_length)/odd_length)
    errors = []
    for label in range(1, modulus, 2):
        if label % 3 == 0:
            continue
        chi = dirichlet_char(modulus, label)
        k = int(np.argmin(np.abs(odd_roots-complex(chi(odd_generator)))))
        if odd_length == 6 and k not in (1, 4):
            continue
        gen = complex(chi(generator))
        j = int(np.argmin(np.abs(roots-gen)))
        if abs(roots[j]-gen) > 1e-11:
            continue
        bit = int(chi(sign).real < 0)
        errors.append(abs(logs[-k, bit, -(2*j+1)]-complex(chi.l(2).log())))
    assert len(errors) == 4*n and max(errors) < 1e-12
    return errors


def contiguous(values, high):
    """Normalized axis transforms with a 40-term separable Taylor twiddle."""
    low = len(values)//high
    z = (-2j*np.pi/len(values)) * np.outer(np.arange(high), np.arange(low))
    term = np.ones_like(z)
    twist = term.copy()
    for k in range(1, 40):
        term *= z/k
        twist += term
    partial = np.fft.fft(values.reshape(high, low), axis=0)/high
    return (np.fft.fft(partial*twist, axis=1)/low).T.ravel()


def transforms(m, odd):
    q = 1 << m
    n = q//4
    grid = unit_grid(2*q, odd)
    logs = np.log1p(np.fft.fftn(kernel(grid, 2*q*odd, 2)))
    direct = characters(grid, logs) if m <= 5 else []
    lookup = {pow(5, j, 2*q): j for j in range(2*n)}
    odd_log = {pow(2, j, odd): j for j in range(len(grid))}
    atoms = []
    for u, a in prime_powers(q):
        bit = int(u % 4 == 3)
        j = lookup[(-u if bit else u) % (2*q)]
        atoms.append((u, a, bit, j, odd_log[u % odd]))
    largest_tail = largest_error = 0
    for k in ((0, 1) if odd == 3 else (1, 4)):
        for sign in (0, 1):
            row = logs[-k, sign, -1::-2]
            coefficients = np.fft.fft(row)/n
            lead = np.zeros(n, dtype=complex)
            for u, a, bit, j, t in atoms:
                phase = np.exp(1j*np.pi*(j/n + 2*t*k/len(grid) + sign*bit))
                lead[j % n] = phase/(a*u*u)
            tail = q*q*np.max(abs(coefficients-lead))
            assert tail < 20/3
            largest_tail = max(largest_tail, tail)
            for width in {(m-2)//2, (m-1)//2}:
                err = np.max(abs(contiguous(row, 1 << width)-coefficients))
                assert err < 1e-13
                largest_error = max(largest_error, err)
    return direct, 4*n, largest_tail, largest_error


if __name__ == "__main__":
    ctx.prec = 108
    ctx.threads = 1
    start = process_time()
    limits()
    controls = [splits(m) for m in range(10, 17)]
    print("Total balanced splits and certified rows", *(sum(x) for x in zip(*controls)))
    cases = [(4, 3), (5, 3), (4, 9), (11, 3), (14, 3), (15, 9)]
    trials = [transforms(m, odd) for m, odd in cases]
    direct = [e for errors, *_ in trials for e in errors]
    print("FLINT character checks and largest error", len(direct), max(direct))
    print("Coefficient checks, maximum scaled tail, maximum Taylor transform error",
          sum(t[1] for t in trials), max(t[2] for t in trials), max(t[3] for t in trials))
    print("CPU seconds", round(process_time()-start, 4))
