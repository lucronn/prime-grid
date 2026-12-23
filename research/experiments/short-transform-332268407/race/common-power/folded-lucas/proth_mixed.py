"""Check the mixed bit and character obstruction for the Proth sign game."""

from cmath import exp, pi
from itertools import product
from math import isqrt

from proth_twist import factor, legendre


def margins():
    m = 332_192_752
    degree_bits = 1_000_000
    for depth, degree, thresholds, probes in (
        (100_000, 7, 1024, 1024),
        (64, 9, 256, 1024),
        (64, 6, 320, 100_000),
        (64, 3, 1024, 1_000_000),
    ):
        assert probes < 2**20
        h = degree+1
        corners = 1 << h
        s = (m//4-31*h-30-degree_bits//2)//corners-depth
        bits = (s+depth)*(2*corners-2)
        loss = (29*degree+12)*thresholds+2*probes
        assert bits < m and s-loss >= 244
        assert (30*h+(s+depth)*corners)*2+h+degree_bits+26 <= m//2
        print(depth, degree, thresholds, probes, "bias exponent", s-loss-2)


def check_masks(p):
    count = 0
    for e in range(1, p.bit_length()):
        if (p-1) % (1 << e):
            break
        for x in range(p-1):
            y = ((x+1)*((p-1) >> e)) % p
            assert ((y << e)//p) == x % (1 << e)
            count += 1
    return count


def character_cases(p, depth):
    """Expand the exact character sum at each label, including nonsupport."""
    w = 1 << depth
    generator = next(g for g in range(2, p)
                     if all(pow(g, (p-1)//q, p) != 1 for q in factor(p-1)))
    chi = [0]+[legendre(t, p) for t in range(1, p)]
    log = {pow(generator, i, p): i for i in range(p-1)}
    symbol = [0]+[exp(pi*1j*(log[z] % (2*w))/w) for z in range(1, p)]
    signal = [0]*p
    for t in range(1, p):
        signal[pow(t, w, p)] += chi[t]
    for z in range(p):
        assert abs(signal[z]-sum(symbol[z]**a for a in range(1, 2*w, 2))) < 1e-10
        for observed in (-1, 0, 1):
            value = chi[(z*z-1) % p]
            event = 1-value*value if observed == 0 else (value*value+observed*value)/2
            assert event == (value == observed)
    checked = 0
    # Include overlapping roots of the probe and the two shifted inputs.
    for shift in (1, 3):
        target = [signal[x]*signal[(x+shift) % p] * chi[x]*chi[(x+shift) % p]
                  for x in range(p)]
        expanded = [0j]*p
        for first, second in product(range(1, 2*w, 2), repeat=2):
            exponents = (first+w, second+w)
            assert all(e % 2 for e in exponents)
            field = [symbol[x]**exponents[0]*symbol[(x+shift) % p]**exponents[1]
                     for x in range(p)]
            expanded = [u+v for u, v in zip(expanded, field)]
            # Sum by differences, with the potentially cancelling shifts separated.
            corr = [sum(field[(x+j) % p]*field[x].conjugate() for x in range(p))
                    for j in range(p)]
            for j, total in enumerate(corr):
                if j not in (0, (p-shift) % p):
                    assert abs(total)**2 <= 16*p+1e-7
            for frequency in (0, 1, p//2):
                tones = [exp(2j*pi*x*frequency/p) for x in range(p)]
                square = abs(sum(a*b for a, b in zip(tones, field)))**2
                assert abs(square-sum(a*b for a, b in zip(tones, corr))) < 1e-7
                checked += 1
        assert max(abs(a-b) for a, b in zip(expanded, target)) < 1e-8
    return p, checked


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    margins()
    masks = labels = sums = 0
    for p in (17, 41, 97, 113):
        assert all(p % i for i in range(2, isqrt(p)+1))
        masks += check_masks(p)
        for depth in range(1, 4):
            if (p-1) % (2 << depth) == 0:
                cases, tests = character_cases(p, depth)
                labels += cases
                sums += tests
    print("digit masks, character entries, squared sums", masks, labels, sums)
