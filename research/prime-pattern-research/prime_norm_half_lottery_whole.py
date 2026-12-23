"""Whole-interval stride, simultaneous classes and mixed-modulus survivor counts."""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import ceil, floor, gcd, isqrt, prod, sqrt

import numpy as np
from flint import fmpz

from prime_norm_half_jump import positive
from prime_norm_half_lottery_linear import HI, LO
from prime_norm_half_lottery_pull import first, inverse_table, second
from prime_norm_prefix import H, L, LOSS
from structure import primes_through


def parameters():
    k, d = H//2, 117_521_287
    s = k-20
    wheel_bits = 48_574_163
    q_bits = s+7+wheel_bits
    anchor_bits = H-d-wheel_bits-57
    assert s+6 > d and 3*d-H-26 > 60
    assert anchor_bits >= k+912
    assert H-q_bits-56-32 > 0
    # 2 frozen ranges, character L2 cost, class loss sqrt(256), slope length.
    pair_overhead = 1+105+4+89
    assert 2*(pair_overhead+222) < H-q_bits-d
    assert 9*2**19+2 < 2**23
    assert Fraction(3, 4)+Fraction(2**40*2, 96*2**56) < 1
    omega = 2_063_687
    strip_bits = s+2+wheel_bits
    main_log = 2*s-strip_bits-4
    error_log = (strip_bits+omega+1)//2+110
    assert main_log-error_log > 5_000_000
    print("q bits at most, anchor bits at least, pair error below power of two",
          q_bits, anchor_bits, ceil(Fraction(q_bits+d-H, 2))+pair_overhead)
    print("mixed survivor log2 lower main, upper error, gap", main_log, error_log,
          main_log-error_log)

    u = L/(Fraction(".03240017180909")*(H-33)*HI)-Fraction(1, 2**180)
    v = L/(Fraction(".03240017066179")*(H-34)*LO)+Fraction(1, 2**180)
    pair = v*v+Fraction(1, 2**180)
    extra = v*(H-34)/(H-290)/2**25+Fraction(L, 2**127)
    assert u > Fraction(1, 4)
    acceptance = Fraction(15, 248)
    assert (1-acceptance)**1024 < Fraction(1, 2**89)
    # Use the lower wheel bit bound on the independent uniform words.
    common = H-d-48_000_000-57 + H-s-7-48_000_000-88
    expected = ceil((common+48_574_160/acceptance)/8)
    maximum = ceil((common+48_574_160*1024)/8)
    seconds = [ceil(Fraction(maximum*t, 41_524_201)) for t in (16, 80)]
    depth, tail = H-d-34, d-2
    squares, linear = 2*depth+tail, 3*depth+tail
    print("expected and capped bytes upper, seconds at cap", expected, maximum, seconds)
    print("squares and linear per proof", squares, linear)
    base = (365-75)*86400-10800-2*squares*Fraction(".0066899224")
    for width, capacity in ((23, 3), (24, 5), (25, 10)):
        n, bits = 2**width, 1+width*capacity
        denominator = (capacity+1)**2//4
        gross = (capacity*n*u/L-n*(n-1)*pair/L**2)/denominator
        net = gross-LOSS-n*extra/L-Fraction(1, 2**89)
        assert net > Fraction(".5")
        print("width, capacity, net", width, capacity, float(net))
        for visits in (n, n*bits):
            fees = Fraction(n+bits+visits, 1000)
            print("visits, seconds", visits, floor(base-seconds[1]-fees-Fraction(2*linear, 1000)),
                  floor(base-seconds[0]-fees))


def sampler():
    n, depth, anchors, slopes = 16, 8, 4, 3
    stats = Counter()
    for wheel in (15, 105):
        m, q = 2*depth*wheel, 128*n*wheel
        classes = [c for c in range(depth-1, q, 2*depth)
                   if c % 3 == 1 and c % 5 == 2 and gcd(c, wheel) == 1]
        base = next(c for c in range(depth-1, 30*depth, 2*depth) if c % 15 == 7)
        sampled = [base+30*depth*r+m*t for r in range(wheel//15)
                   if gcd(base+30*depth*r, wheel//15) == 1 for t in range(q//m)]
        assert sorted(sampled) == classes
        assert len(classes) == sum(gcd(c, q) == 1 for c in range(q))//(8*depth)
        assert len(classes) > 1
        # All C below q are sorted by their lifts within each class modulo m.
        for c in {r % m for r in classes}:
            values = sorted(r+q*a for r in classes if r % m == c for a in range(anchors))
            assert values == list(range(c, q*anchors, m))
        stats["classes"] += len(classes)
        class_set = set(classes)
        limit = q*(2+anchors+3*(2*slopes-1)+6)
        sieve = bytearray([1])*(limit+1)
        sieve[0:2] = bytes(2)
        for p in range(2, isqrt(limit)+1):
            if sieve[p]:
                sieve[p*p::p] = bytes((limit-p*p)//p+1)
        for gap in (1, 2, 3):
            step = 2*gap*q
            by_class = defaultdict(list)
            for value in range(q, limit):
                if sieve[value] and value % q in class_set:
                    by_class[value % step].append(value)
            for i in range(4-gap):
                pairs = 0
                frozen = 0
                for a, b, c in product(range(anchors), range(slopes), classes):
                    v = q*(1+a+i*(2*b+1))+c
                    pairs += int(fmpz(v).is_prime() and fmpz(v+gap*q*(2*b+1)).is_prime())
                for z in range(anchors+3*(2*slopes-1)):
                    bs = [b for b in range(slopes) if 0 <= z-i*(2*b+1) < anchors]
                    if not bs:
                        stats["empty windows"] += 1
                        continue
                    assert bs == list(range(min(bs), max(bs)+1))
                    start = q*(1+z+gap*(2*bs[0]+1))
                    stop = start+step*len(bs)
                    assert stop <= limit
                    for c in classes:
                        seq = by_class[(start+c) % step]
                        count = bisect_right(seq, stop)-bisect_right(seq, start)
                        assert count == sum(sieve[q*(1+z+gap*(2*b+1))+c] for b in bs)
                        frozen += sieve[q*(1+z)+c]*count
                        stats["window checks"] += 1
                assert pairs == frozen
                stats["prime pairs"] += pairs
                stats["pair panels"] += 1
    print("sampler", dict(stats))
    assert stats["prime pairs"] and stats["empty windows"]


def reflection():
    stats = Counter()
    for n in (16, 64, 256):
        modulus = 4*n*n
        v_range = range(-n//2, n//2)
        inv = {first(v, 0) % n: v for v in v_range}
        inverse = inverse_table(modulus)
        pos = positive(96*n*n+31)
        for adjustment, multiplier in product((-3, 0, 5), (1, 3, 5)):
            e, f = 3*n*n//4+adjustment, 4*multiplier
            targets = [e+n*f*i for i in range(4) if e+n*f*i < n*n]
            hits = Counter()
            for t in v_range:
                v = inv[(e-second(t)) % n]
                guess = (n-1)//3-v
                c = 1 if guess < n//2 else -2
                w = (n*c-1)//3-v
                assert w in v_range
                delta = first(v, 0)+second(t)-e
                q = delta//n
                other = q+c*(2*n*c-(12*v-1))//3
                assert first(w, 1)+second(t)-e == n*other
                stats["reflections"] += 1
                stats["wrong reflection"] += first(guess, 1) != first(w, 1)
                stats["both even"] += q % 2 == other % 2 == 0
                candidates = [value for value in (q, other) if value % 4 == 0]
                assert len(candidates) <= 1
                if candidates:
                    stats["mod four"] += 1
                    i, remainder = divmod(candidates[0], f)
                    if not remainder and 0 <= i < len(targets):
                        hits[i] += 1
                        stats["exact hits"] += 1
                for branch, z in enumerate((v, w)):
                    root = inverse[(e-first(z, branch)) % modulus]
                    slope = n*f*pow(16*root+3, -1, modulus)
                    for i in range(4):
                        actual = inverse[(e+n*f*i-first(z, branch)) % modulus]
                        assert (root+slope*i) % modulus == actual
                        stats["affine inverses"] += 1
                        stats["wrong derivative"] += (root+n*f*i) % modulus != actual
            for index, target in enumerate(targets):
                assert hits[index] == pos[96*target+31]
                stats["slot comparisons"] += 1
    print("reflection", dict(stats))
    for key in ("both even", "wrong reflection", "wrong derivative", "exact hits"):
        assert stats[key] > 0


def local(modulus, branch, e):
    indices = np.arange(modulus)
    a = first(indices, branch)
    b = second(indices)
    return (a[:, None]+b[None, :]-e) % modulus == 0


def spectrum():
    stats = Counter()
    for p in primes_through(43):
        if p < 5:
            continue
        for e in range(p):
            if (96*e+31) % p == 0:
                continue
            graph = local(p, 0, e)
            transform = abs(np.fft.fft2(graph))
            expected = p-(1 if p % 3 == 1 else -1)
            assert graph.sum() == expected
            assert np.max(transform.ravel()[1:]) <= 2*sqrt(p)+1e-8
            stats["odd frequencies"] += p*p
    for n, odd in product((4, 8, 16), (5, 7, 35)):
        dyadic = 4*n
        modulus = dyadic*odd
        factors = [p for p in (5, 7) if odd % p == 0]
        rho = prod(p-(1 if p % 3 == 1 else -1) for p in factors)
        for e in range(35):
            if gcd(96*e+31, odd) != 1:
                continue
            for branch in (0, 1):
                graph = local(odd, branch, e)
                assert graph.sum() == rho
                transform = np.fft.fft2(graph)
                for axis in (0, 1):
                    norms = np.sum(abs(transform)**2, axis=axis)
                    assert max(norms) <= odd*2**len(factors)*rho+1e-6
                    stats["odd row norms"] += len(norms)
                for exponent in range(dyadic.bit_length()):
                    d = 1 << exponent
                    h = d*odd
                    reduced = abs(np.fft.fft2(local(d, branch, e)))
                    if d > 1:
                        reduced[::2, ::2] = 0
                    assert reduced.max() < 2*sqrt(d)+1e-7
                    weights = np.fft.fft(np.bincount(np.arange(n) % h, minlength=h))
                    assert np.sum(abs(weights[1:])**2) <= h*n+1e-6
                    stats["dyadic and interval checks"] += 1
                for length in (n, modulus):
                    x = np.arange(-length//2, length//2)
                    aa = first(x, branch) % modulus
                    bb = second(x) % modulus
                    left = np.bincount(aa, minlength=modulus)
                    right = np.bincount(bb, minlength=modulus)
                    counts = np.fft.ifft(np.fft.fft(left)*np.fft.fft(right)).real
                    direct = sum(int(right[(e-int(a)) % modulus]) for a in aa)
                    assert abs(counts[e % modulus]-direct) < 1e-7
                    if length == modulus:
                        assert direct == dyadic*rho
                        stats["wrong density"] += direct != modulus
                    else:
                        stats["missing constant"] += round(direct-n*n*dyadic*rho/modulus**2) != direct
                    stats["inversions"] += 1
    print("spectra", dict(stats))
    assert stats["wrong density"] and stats["missing constant"]


def joint_energy():
    s, d = H//2-20, 117_521_287
    q_bits = s+7+48_574_163
    strip_bits = q_bits-5
    main_log = 2*s-strip_bits-4
    error_log = (strip_bits+1)//2+110
    assert main_log-error_log > 10_000_000
    assert 2*Fraction(".03240017180909")*H*HI < 2**24
    bad_log = 212+8+114+q_bits+d-H
    assert bad_log < -600
    print("revised error exponent, gap, bad-class exponent, support exponent",
          error_log, main_log-error_log, bad_log, H-q_bits-56-24)
    stats = Counter()
    for n, odd in product((4, 8, 16), (5, 7, 35)):
        for e, branch in product(range(35), (0, 1)):
            if gcd(96*e+31, odd) != 1:
                continue
            graph = local(odd, branch, e)
            data = abs(np.fft.fft2(graph))**2
            energy = odd**2*int(graph.sum())
            assert abs(data.sum()-energy) < 1e-6
            stats["complete energies"] += 1
            for exponent in range((4*n).bit_length()):
                h = (1 << exponent)*odd
                weights = abs(np.fft.fft(np.bincount(np.arange(n) % h, minlength=h)))
                assert weights[0] == n
                half = weights[1:h//2+1]
                norms, limits = [], []
                for start in range(0, len(half), odd):
                    block = half[start:start+odd]
                    norm = np.linalg.norm(block)
                    if start == 0:
                        bound = sqrt(h*n)
                        stats["wrong first bound"] += norm > h/(2*sqrt(odd))+1e-7
                    else:
                        bound = h/(2*(start//odd)*sqrt(odd))
                    norms.append(norm)
                    limits.append(bound)
                assert np.all(np.outer(norms, norms) <= np.outer(limits, limits)+1e-6)
                stats["block pairs"] += len(norms)**2
                assert sum(weights[1:]) <= h*(1+h.bit_length())
                stats["axis bounds"] += 1
    print("two-axis tests", dict(stats))
    assert stats["wrong first bound"] > 0


def index_parities():
    stats = Counter()
    for n in (64, 256):
        pos = positive(96*n*n+31)
        initial = n*n//2
        interval = range(-n//2, n//2)
        table = Counter(first(v, branch)+second(t) for v in interval
                        for t in interval for branch in (0, 1))
        for odd in (1, 5, 7):
            step = 4*n*odd
            starts = [e for e in range(initial, initial+12) if gcd(96*e+31, odd) == 1]
            assert len(starts) >= 4
            for e in starts[:4]:
                grouped = Counter()
                for value, count in table.items():
                    z, rem = divmod(value-e, step)
                    if rem == 0 and z >= 0 and value < n*n:
                        grouped[z] += count
                for z, target in enumerate(range(e, n*n, step)):
                    label = 96*target+31
                    assert grouped[z] == pos[label]
                    if fmpz(label).is_prime():
                        assert grouped[z] == 1
                        stats["prime positions"] += 1
                    stats["indices"] += 1
                    stats["nonzero parities"] += grouped[z] % 2
                    stats["full cancellations"] += grouped[z] > 0 and grouped[z] % 2 == 0
    print("fixed class", dict(stats))
    assert stats["prime positions"] and stats["full cancellations"]


if __name__ == "__main__":
    parameters()
    sampler()
    reflection()
    spectrum()
    joint_energy()
    index_parities()
