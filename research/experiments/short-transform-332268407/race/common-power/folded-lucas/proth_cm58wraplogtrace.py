"""Logarithms of residue convolutions as group tests on 1 + k*2^m."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd, log2, prod
from statistics import median
from time import process_time

import numpy as np
from flint import acb, arb, ctx, dirichlet_char, fmpz

from proth_cm58wrapkernel import M, proth

DEPTH = 144
BLOCKS = 45
PAIRS = 64
R = 3**1024
CUTOFF = 1 << 380


def unit_grid(two_part, odd=3):
    """CRT axes for powers of 2 modulo 3^d, the sign mod 4 and powers of 5."""
    assert 8 <= two_part < 2**30 and two_part & (two_part-1) == 0
    powers = np.empty(two_part//4, dtype=np.int64)
    powers[0] = 1
    stride = 1
    factor = 5
    while stride < len(powers):
        powers[stride:2*stride] = (powers[:stride]*factor) % two_part
        factor = factor**2 % two_part
        stride *= 2
    dyadic = np.stack((powers, two_part-powers))
    mod_odd = np.array([pow(2, i, odd) for i in range(2*odd//3)])[:, None, None]
    lift = ((mod_odd-dyadic) * pow(two_part, -1, odd)) % odd
    return dyadic + two_part*lift


def kernel(entries, modulus, s):
    """Zeta(s,a/D)/D^s with the identity atom removed before rounding."""
    x = entries / modulus
    y = 1.0/(16.0+x)
    bernoulli = (1/6, -1/30, 1/42, -1/30, 5/66, -691/2730)
    tail = np.zeros_like(y)
    for j in range(len(bernoulli), 0, -1):
        coeff = bernoulli[j-1]*prod(s+t for t in range(2*j-1))/factorial(2*j)
        tail = coeff + y*y*tail
    terms = y**(s-1)*(1/(s-1) + 0.5*y + y*y*tail)
    for j in range(15, 0, -1):
        terms += 1.0/(x+j)**s
    atoms = 1.0/entries.astype(float)**s
    atoms[0, 0, 0] = 0.0
    return atoms + terms/modulus**s


def level(m, b):
    q = 1 << m
    two_part = q << b
    entries = unit_grid(two_part)
    f = kernel(entries, 3*two_part, 2)
    values = np.fft.ifftn(np.log1p(np.fft.fftn(f)))
    return entries, q*q*values


def value(table, n):
    entries, values = table
    index, = np.flatnonzero(entries == n)
    return float(values.real.flat[index])


def exact_table(two_part):
    """Independent interval implementation from Dirichlet L-values."""
    d = 3*two_part
    rows = []
    for j in range(1, d):
        if gcd(j, d) == 1:
            chi = dirichlet_char(d, j)
            rows.append((chi, chi.l(2).log()))
    assert len(rows) == two_part
    return rows


def controls():
    samples = 0
    largest = 0
    for two in (16, 32, 64):
        rows = exact_table(two)
        for m in range(3, two.bit_length()-1, 2):
            q = 1 << m
            b = two.bit_length()-1-m
            entries, values = level(m, b)
            assert len(np.unique(entries)) == two
            assert np.max(abs(values.imag)) < 1e-12
            for k in range(2, 3 << b, 3):
                a = 1 + q*k
                exact = sum(chi(a).conjugate()*v for chi, v in rows)*q*q/two
                observed = value((entries, values), a)
                err = abs(exact-observed)
                assert err < arb(2)**-39 and exact.imag.contains(0)
                largest = max(largest, float(err))
                samples += 1
    print("Interval L-value comparisons, maximum difference", samples, largest)


def locate(m):
    """Follow only the heavier child, using the first-term certificate to stop."""
    q = 1 << m
    r = 2
    for b in range(1, 9):
        width = 3 << b
        table = level(m, b)
        other = r + width//2
        left = value(table, 1+q*r)
        right = value(table, 1+q*other)
        if right > left:
            r = other
        if max(left, right) > 2/width**2 + 1e-8:
            assert r < q*q
            return r, b
    raise AssertionError("No isolated multiplier")


def steep_trace():
    """Resolve competing residue classes using only the signed character average."""
    q = 32
    r = 2
    with ctx.workprec(300):
        for b in (1, 2):
            d = (3*q) << b
            total = acb(0)
            for j in range(1, d, 2):
                if j % 3 == 0:
                    continue
                chi = dirichlet_char(d, j)
                if chi(1+d//2).real < 0:
                    total += chi(1+q*r).conjugate()*chi.l(28).log()
            contrast = total*2*q**28/(d//3)
            assert contrast.imag.contains(0) and abs(contrast.real) > arb("4.6e-26")
            if contrast.real < 0:
                r += 3 << (b-1)
            print("Steep signed level, contrast, selected residue", b, contrast.real.str(12), r)
    assert r == 8 and proth(1+q*r) and fmpz(1+q*r).is_prime()


def reference(m):
    q = 1 << m
    return next(k for k in range(2, q, 3) if proth(1+q*k))


def twisted_level(m, b, odd):
    """All twists mod 3^d together. Keep only odd powers of the generator mod 3."""
    q = 1 << m
    s = 1 + 1/m
    assert m <= 9  # log zeta(s) < pi, so the principal branch agrees here.
    two = q << b
    entries = unit_grid(two, odd)
    f = kernel(entries, odd*two, s)
    logs = np.log1p(np.fft.fftn(f))
    dyadic = np.fft.ifftn(logs, axes=(1, 2))
    channels = (dyadic - np.roll(dyadic, odd//3, axis=0)) * (q**s/2)
    return entries[0] % two, channels


def twisted_value(table, n, two):
    entries, channels = table
    i, j = (int(t[0]) for t in np.where(entries == n % two))
    return channels[:, i, j]


def check_twists():
    """Recover all six twists from direct L-values without using a discrete transform."""
    q, two, odd = 8, 16, 9
    d = two*odd
    gen = 1 + two*pow(two, -1, odd)
    s = arb(4)/3
    table = twisted_level(3, 1, odd)
    rows = []
    for i in range(1, d):
        if gcd(i, d) != 1:
            continue
        chi = dirichlet_char(d, i)
        rows.append((chi, chi.l(s).log()))
    largest = 0
    for k in (2, 5):
        n = 1+q*k
        actual = twisted_value(table, n, two)
        reference = [acb(0) for _ in range(6)]
        for a in (1, 3, 5):
            lift = n + two*((pow(2, a, odd)-n)*pow(two, -1, odd) % odd)
            assert lift % odd == pow(gen, a, odd)
            mass = sum(chi(lift).conjugate()*log_l for chi, log_l in rows)*arb(q)**s/len(rows)
            for j in range(6):
                reference[j] += mass * (acb(0, -2*j*a)*arb.pi()/6).exp()
        for expected, observed in zip(reference, actual):
            error = abs(expected - complex(observed))
            assert error < arb(2)**-40
            largest = max(largest, float(error))
    print("Direct versus FFT twists, maximum difference", 12, largest)


def tilted_benchmark():
    """Run the proposed block comparisons on real small L-values, with a smaller twist group."""
    odd = 27
    rng = np.random.default_rng(2026121739)
    start = process_time()
    cases = []
    for m in (3, 5, 7, 9):
        q = 1 << m
        r = 2
        for b in range(1, 6):
            table = twisted_level(m, b, odd)
            other = r + (3 << (b-1))
            left = twisted_value(table, 1+q*r, q << b)
            right = twisted_value(table, 1+q*other, q << b)
            samples = rng.integers(len(left), size=(BLOCKS, PAIRS))
            vote = (abs(left[samples])**2-abs(right[samples])**2).sum(axis=1)
            if np.count_nonzero(vote < 0) > BLOCKS//2:
                r = other
        cases.append((m, r))
    elapsed = process_time()-start
    checks = [bool(fmpz(1+(k << m)).is_prime()) for m, k in cases]
    assert all(proth(1+(k << m)) == prime for (m, k), prime in zip(cases, checks))
    assert all(checks)
    print("Reduced randomized searches (m, k), primes, CPU ms", cases, checks, 1000*elapsed)


def sparse_checks():
    """Try to read a signed first split from a sample of the surviving characters."""
    rng = np.random.default_rng(2026121741)
    for m in (9, 11, 13, 15):
        q = 1 << m
        grid = unit_grid(2*q)
        logs = np.log1p(np.fft.fftn(kernel(grid, 6*q, 2)))
        phase = np.fft.ifftn(grid == 1+2*q)*grid.size
        signed = (phase*logs).real[:, :, 1::2].ravel()
        truth = q*q*signed.mean()
        check = grid, q*q*np.fft.ifftn(logs)
        assert abs(truth - value(check, 1+2*q) + value(check, 1+5*q)) < 1e-7
        assert signed.std() > 0.024
        estimates = rng.choice(signed, size=(512, 512)).mean(axis=1)*q*q
        print("Split m, contrast, SD per term, correct signs / 512, absolute errors < 1",
              m, round(truth, 8), round(signed.std(), 7),
              int((estimates*truth > 0).sum()), int((abs(estimates-truth) < 1).sum()))
    # An actual prime aliased into every small subgroup at the prize exponent.
    witness = 1 + (101 << 513)
    assert witness.bit_length() == 520 and witness % 24 == 17
    assert proth(witness) and fmpz(witness).is_prime()
    assert arb(2).sqrt()/50 - arb(1)/256 > arb("0.024")
    assert (arb.pi()**2/9).log() < arb("0.1")
    error = 0.56*0.2/(0.024*2**10) + 0.4/(0.024*2**12)
    assert error < 0.01
    print("Aliased auxiliary prime bits, iid sign upper endpoint exponent, sign bound",
          witness.bit_length(), 4*M-24, 0.5+error)


def benchmark():
    samples = range(3, 14, 2)
    records = []
    for _ in range(5):
        start = process_time()
        results = [locate(m) for m in samples]
        mid = process_time()
        direct = [reference(m) for m in samples]
        records.append((mid-start, process_time()-mid))
    for m, (k, b) in zip(samples, results):
        n = 1 + (k << m)
        assert k < 1 << m and bool(fmpz(n).is_prime()) and proth(n)
        assert b <= 8 and k % 3 == 2
    print("Exponent, FFT multiplier, splits, first Proth multiplier",
          [(m, *x, k) for m, x, k in zip(samples, results, direct)])
    print("Median CPU ms, log FFT versus Proth", *(round(1000*median(t), 6) for t in zip(*records)))


def shortest():
    """Gauss reduction of {(u,v) : u + 2^M v = 0 (mod R)}."""
    q = pow(2, M, R)
    a = (R, 0)
    b = (-q, 1)

    def dot(x, y):
        return x[0]*y[0] + x[1]*y[1]

    while True:
        if dot(a, a) < dot(b, b):
            a, b = b, a
        norm = dot(b, b)
        if 2*abs(dot(a, b)) <= norm:
            break
        t = (2*dot(a, b)+norm)//(2*norm)
        a = (a[0]-t*b[0], a[1]-t*b[1])
    assert abs(a[0]*b[1]-a[1]*b[0]) == R
    assert all((u+q*v) % R == 0 for u, v in (a, b))
    assert norm > 2**1614 > (2*CUTOFF)**2 + CUTOFF**4
    print("Shortest vector log2 length", 0.5*log2(norm))


def bounds():
    assert M == 332_192_807 and (1 + 2*pow(2, M, 97)) % 97 == 0
    assert (1 + 5*pow(2, M, 7)) % 7 == 0
    digits = (M*arb(2).log()+arb(8).log()) / arb(10).log()
    assert digits > 100_000_000
    # One signed, untwisted trace per split at each of these settings.
    for s, splits, bits in ((2, 53, 114), (3, 40, 127), (4, 35, 150),
                            (8, 30, 255), (28, 27, 804)):
        positive_floor = Fraction(1, (3 << 26)**s * 2**splits) - Fraction(1, 2**bits)
        zeta_upper = 1 + Fraction(1, 2**s) + Fraction(1, 2**(s-1)*(s-1))
        assert positive_floor > zeta_upper/(3 << splits)**s
        print("Exponent, splits, accuracy bits, final margin ratio",
              s, splits, bits, float(positive_floor*(3 << splits)**s/zeta_upper))
    # Error control for the independent randomized descent.
    tail = Fraction(1, CUTOFF) + Fraction(2*M*(1+M), R)
    assert tail < Fraction(1, 2**379)
    initial = Fraction(1, 2**58)
    assert 28*(M+1)*2 < M*58
    minimum = initial / 3**DEPTH
    assert minimum > Fraction(1, 2**287) > Fraction(2, (3 << DEPTH)**2)
    # Bound on the perturbation of a block after dividing by its true parent energy.
    change = 32*arb(2).sqrt()*arb(2)**(-161+144) + 2*arb(2)**(-322+288)
    assert change < arb(1)/40
    cantelli = 1/(1+PAIRS*(Fraction(1, 3)-Fraction(1, 40))**2)
    failure = cantelli + Fraction(1, 256) + 2*PAIRS*tail*2**324
    assert failure < Fraction(1, 6)
    union = DEPTH*sum(comb(BLOCKS, i)*5**(BLOCKS-i) for i in range(BLOCKS//2+1, BLOCKS+1))
    risk = Fraction(union, 6**BLOCKS)
    assert risk < Fraction(166, 10**7)
    calls = 2*DEPTH*BLOCKS*PAIRS
    print("Minimum squared signal log2, block risk, total risk, traces",
          -58-DEPTH*log2(3), float(failure), float(risk), calls)
    print("T4 seconds per trace after reserving two tests and setup", (31536000-4601000)/calls)


def fourth_moment():
    """Test pair-product multiplicities with the actual M, no prime labels required."""
    q = pow(2, M, R)
    ids = [(1 + k*q) % R for k in range(2, 3*80, 3)]
    pairs = Counter(x*y % R for x in ids for y in ids)
    assert sorted(pairs.values()) == [1]*80 + [2]*(80*79//2)
    assert sum(c*c for c in pairs.values()) == 2*80**2-80
    print("Actual-exponent ordered products and fourth moment", 80**2, sum(c*c for c in pairs.values()))


if __name__ == "__main__":
    ctx.prec = 112
    ctx.threads = 1
    start = process_time()
    controls()
    benchmark()
    steep_trace()
    check_twists()
    tilted_benchmark()
    sparse_checks()
    shortest()
    bounds()
    fourth_moment()
    print("CPU seconds", round(process_time()-start, 5))
