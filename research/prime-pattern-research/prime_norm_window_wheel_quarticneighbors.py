"""Direct ordinary parity, inert square collisions and conditional neighborhood bounds."""

from fractions import Fraction
from math import isqrt, prod

from flint import fmpz

from prime_norm_window_wheel_quarticprimecolumns import convolution, dilate
from prime_norm_window_wheel_quarticthreeforms import LOW, HIGH, prime_list


def square(n):
    return isqrt(n)**2 == n


def counts(n):
    assert n % 8 == 1
    gaussian = sum(square(n-y*y) for y in range(4, isqrt(n)+1, 4))
    positive = sum(square(n-2*y*y) for y in range(2, isqrt(n//2)+1, 2))
    real = sum(square(n+2*y*y) for y in range(2, isqrt(n//2)+1, 2))
    return gaussian, positive, real


def parity(limit):
    h = {i*i for i in range(1, isqrt(limit)+1)}
    delta = {n for n in h if n % 2}
    assert delta == h ^ dilate(h, 4, limit)
    f = convolution(delta, dilate(h, 16, limit), limit)
    delta3 = convolution(delta, dilate(delta, 2, limit), limit)
    delta20 = convolution(dilate(delta, 4, limit), dilate(delta, 16, limit), limit)
    assert dilate(f, 4, limit) ^ convolution(delta3, f, limit) == delta20
    correction = {n for n in h if isqrt(n) % 4 == 3}
    total = set()
    primes = set()
    for n in range(1, limit+1, 8):
        triple = counts(n)
        assert triple[0] % 2 == (n in f)
        if sum(triple) % 2:
            total.add(n)
        if fmpz(n).is_prime():
            primes.add(n)
    assert total == f ^ correction and correction and primes <= f
    if limit == 16384:
        assert (len(f), len(correction), len(total), len(f & h)) == (627, 32, 635, 30)
    print("Limit, F, correction, S, F at squares, primes, nonsquare false marks",
          limit, len(f), len(correction), len(total), len(f & h), len(primes), len(f-h-primes))


def examples():
    def once(n):
        return n % 7 == 0 and n % 49 != 0

    primes = [p for p in range(1, 12001, 64)
              if fmpz(p).is_prime() and once(p+64) and once(127**2*p+64)]
    assert primes == [2113, 3457, 4801, 7937, 9281, 11969]
    shifted = broken = 0
    for p in primes:
        assert counts(p) == (1, 1, 1) and counts(127**2*p) == (1, 1, 3)
        assert counts(193**2*p) == (3, 3, 3)
        for a in (1, 5, 17):
            for b in (0, 64):
                # a=5 has index 5 mod 8. Enumerate every even y on both forms.
                reference = binary(a*(p+b))
                assert reference == binary(a*(127**2*p+b))
                if b:
                    assert reference == (0, 0)
                    broken += binary(a*(191**2*p+b)) != reference
                shifted += 1
    assert broken
    print("Primes, positive pairs, wrong shifts", primes, shifted, broken)

    first = []
    for h in (1, 23):
        residue = 1265*pow(h*h, -1, 3528) % 3528
        lo = (1 << 25)//(h*h)+1
        start = lo+(residue-lo) % 3528
        p = next(p for p in range(start, (1 << 26)//(h*h)+1, 3528) if fmpz(p).is_prime())
        n = h*h*p
        assert (1 << 25) < n < (1 << 26) and n % 3528 == 1265
        assert counts(n) == (1, 1, 1 if h == 1 else 3)
        assert counts(n+16) == (0, 0, 0)
        first.append((p, n))
    assert counts(1657+16) == (0, 0, 2) and counts(41+16) == (0, 2, 0)
    print("One-neighbor prime and center", first)


def binary(n):
    return tuple(sum(square(n-k*y*y) for y in range(2, isqrt(n//k)+1, 2))
                 for k in (1, 2))


def forbidden(a, t, d, flip, p):
    other = 2*t*pow(2, a, p) if flip else 0
    return (d-other) % p == 0


def matching(a, t, primes, plant=0):
    offsets = [(d, flip) for flip in (False, True) for d in range(-478, 479) if d or flip]
    assert len(offsets) == len(primes) == 1913
    assigned = primes.copy()
    if plant:
        # Force forbidden matches using real offsets in opposite-sign rows.
        used = set()
        for p in primes:
            d = 2*t*pow(2, a, p) % p
            if d > 478:
                d -= p
            if d < -478 or d in used:
                continue
            i, j = assigned.index(p), offsets.index((d, True))
            assigned[i], assigned[j] = assigned[j], assigned[i]
            used.add(d)
            if len(used) == plant:
                break
        assert len(used) == plant
    bad = [i for i, (d, flip) in enumerate(offsets) if forbidden(a, t, d, flip, assigned[i])]
    assert len(bad) >= plant
    if len(bad) == 1:
        i = bad[0]
        j = next(j for j, p in enumerate(assigned) if not forbidden(a, t, *offsets[i], p))
        assigned[i], assigned[j] = assigned[j], assigned[i]
    elif bad:
        rotated = [assigned[j] for j in bad[1:]+bad[:1]]
        for i, p in zip(bad, rotated, strict=True):
            assigned[i] = p
    assert sorted(assigned) == primes
    for p, (d, flip) in zip(assigned, offsets):
        assert not forbidden(a, t, d, flip, p)
    return len(bad)


def panel():
    primes = prime_list(360000)
    wheel = [p for p in primes if 2 < p < 2**18]
    w = prod(wheel)
    assert (len(wheel), w.bit_length()) == (22999, 377192)
    groups = [[p for p in primes if p > 2**18 and p % 8 == c] for c in (3, 7)]
    h = groups[1][1913]
    assert h == 357703
    auxiliary = []
    for group in groups:
        chosen = group[:1913]
        auxiliary.extend(chosen)
        p, q = chosen[:2]
        u, v = pow(2, LOW+1, p), pow(2, LOW+1, q)
        small = independent = 0
        for a in range(LOW, HIGH+1):
            if a in (LOW, HIGH) or a % 512 == 0:
                assert u == pow(2, a+1, p) and v == pow(2, a+1, q)
                independent += 1
            if min(u, p-u) <= 478:
                small += 1
                # The other cubic sign just negates both residues.
                signed = u if u <= 478 else u-p
                assert signed % q != v
            u, v = 2*u % p, 2*v % q
        samples = [LOW, LOW+1, (LOW+HIGH)//2, HIGH-1, HIGH]
        repairs = [matching(a, t, chosen) for a in samples for t in (-1, 1)]
        planted = [matching(LOW, t, chosen, n) for t in (-1, 1) for n in (1, 2)]
        print("Assigned class endpoints, small, independent, samples, repairs, planted",
              chosen[:2], chosen[-1], small, independent, len(repairs), sum(repairs), planted)
    aux = prod(auxiliary)
    assert len(set(auxiliary)) == 3826
    print("Auxiliary bits, wheel plus first and second powers",
          aux.bit_length(), (w*aux).bit_length(), (w*aux**2).bit_length())
    for low_bits, base, dropped in ((70000, w*aux**2, 0), (152900, w*aux, len(auxiliary))):
        bits = base.bit_length()+low_bits
        # 2 sqrt(2) < 3 and log(2 X^4) < 2^29 at both endpoints.
        exponent = bits+2+19+58-600000
        assert h < 2**19 and 4*HIGH+1 < 2**29 and exponent < 0
        epsilon = Fraction(1, 2**(-exponent))
        loss = Fraction(dropped, 2**18)+(1+dropped)*epsilon
        assert loss < 1 and (not dropped or epsilon*max(auxiliary) < 1)
        debit = format(float(loss), '.12g') if dropped else '2^'+str(exponent)
        print("Low bits, modulus bits, error exponent, debit upper", low_bits, bits, exponent, debit)


if __name__ == "__main__":
    parity(16384)
    parity(65536)
    examples()
    panel()
