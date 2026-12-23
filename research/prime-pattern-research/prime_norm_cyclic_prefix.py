"""Fixed low Hasse sections, prime lift coloring and finite variance checks."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, log
from cmath import exp, pi

from prime_norm_cyclic_guards import H, K
from prime_norm_cyclic_order import fold, pascal, support
from prime_norm_cyclic_rank import GUARD_BITS, check_minor, witnesses
from primitive import multiply, rotate
from structure import primes_through


PAIRS = 18_945
SINGLES = 258_153
SMALL = 21_711
LIGHT = 6_577_169+387_667+100


def arithmetic():
    primes = [p for p in primes_through(2**19) if p % 6 == 5]
    assert (len(primes), sum(p.bit_length() for p in primes)) == (SMALL, 387_667)
    assert LIGHT == 6_964_936 and GUARD_BITS == 13_154_438
    bad_fraction = F(2*PAIRS, 2**19)+F(SINGLES, 2**20)
    loss = 2*SINGLES+3*PAIRS
    assert bad_fraction < F(1, 3) and loss == 573_141
    assert (2*PAIRS+SINGLES+1) < 2**19
    assert 32**25 > 2**6*27**25
    gain = PAIRS*6//25
    print("lift fraction, fair loss, biased gain, rank after quarter debit",
          float(bad_fraction), loss, gain, 600_000-loss+gain-1)
    parameters = [(139_780_000, 13_158_430, 1100, GUARD_BITS),
                  (149_750_000, 8_770_000, 600_000, LIGHT)]
    for depth, cut, tau, bits in parameters:
        volume = cut-bits-24
        assert volume > 3*tau+6
        # Radius 16T²/V, at most 2+4pi V radius² primitive rays.
        bad = max(0, 4*tau+8-volume)+5+((H-25)//(2*tau)).bit_length()
        assert bad < tau-33
        main = H-40+6-2*(tau+1)-(depth+cut+bits+7)-28
        error = K-tau+29
        assert main > error+21
        print("uniform depth, volume, bad primes, main, error, margin",
              depth, volume, bad, main, error, main-error)
    base = 48_000_000+6_577_169-SMALL-PAIRS-SINGLES
    v2_max = K-(base+1+457)-4
    assert v2_max == 111_817_598 and (196_000_000-110_944_625) < K+400
    for depth, average in ((187_700_000, False), (196_000_000, True)):
        cut, tau = 8_770_000, 600_000
        log_mod = depth+cut+LIGHT+7
        log_scale = H-36-2*tau
        price = 132+2*log_mod-log_scale-(depth-v2_max)+1
        if average:
            price -= cut-3
        assert price+28+25 < -60
        assert log_mod+25 < log_scale
        print("physical depth, log exceptional, after union", depth, price, price+28+25)


def section(bits, residue, step, size):
    return sum(((bits >> j) & 1) << k for k, j in enumerate(range(residue, size, step)))


def contractions():
    stats = Counter()
    for size in (16, 32, 64, 128):
        left = [j*(3*j-1)//2 for j in range(-10, 11) if j*(3*j-1)//2 < size]
        right = [j*(8*j+3) for j in range(-5, 6) if j*(8*j+3) < size]
        for a in range(1, size, 2):
            u = support((a*x+7 for x in left), size)
            v = support((a*(x+3*i) for x in right for i in (0, 2, 3)), size)
            raw = fold(multiply(u, v), size)
            for bits in range(1, size.bit_length()):
                step = 1 << bits
                for residue in range(step):
                    shift = step-1-residue
                    expected = pascal(section(raw, residue, step, size), size//step)
                    shifted = rotate(u, shift, size)
                    total = multiply(pascal(shifted, size), pascal(v, size))
                    actual = section(total, step-1, step, size)
                    assert actual == expected
                    stats["sections"] += 1
                    stats["lower order error"] += section(total, step-2, step, size) != expected
    assert stats["lower order error"]
    print("contractions", dict(stats))


def coloring():
    # For both primes choose the diagonal lift as a function of its column.
    stats = Counter()
    vertices = list(range(11))
    bad = {}
    for p, targets in ((5, (0,)), (7, (0, 3))):
        for j in vertices:
            constant = next(x for x in range(j, j+p) if x % p not in targets)
            forbidden = {(j+r-constant) % p for r in targets}
            assert j % p not in forbidden
            bad[p, j] = forbidden
            for i in vertices:
                live = (constant+i-j) % p not in targets
                assert live == (i % p not in forbidden)
                assert (constant+p*(i-j)) % p not in targets
    for i, j in product(vertices, repeat=2):
        loses = [i % p in bad[p, j] for p in (5, 7)]
        stats["missing prime"] += sum(loses) == 1
    total_fair = total_biased = 0
    for red5, red7 in product(range(32), range(128)):
        keep = [j for j in vertices if all((red >> (j % p)) & 1 and
                not any(red >> r & 1 for r in bad[p, j]) for p, red in ((5, red5), (7, red7)))]
        for i, j in product(keep, repeat=2):
            assert i % 5 not in bad[5, j] and i % 7 not in bad[7, j]
        total_fair += len(keep)
        total_biased += len(keep)*2**(7-red7.bit_count())
        stats["colorings"] += 1
    assert F(total_fair, 32*128) == F(len(vertices), 32)
    assert F(total_biased, 32*3**7) == F(len(vertices), 27)
    assert stats["missing prime"]
    print("colors", dict(stats))


def transfer():
    # Full character Parseval check on a cyclic unit group, including the principal bias.
    scale = 256
    primes = primes_through(2*scale)
    for modulus in (11, 121):
        powers = [pow(2, j, modulus) for j in range(modulus)]
        phi = len(set(powers))
        assert phi == sum(gcd(j, modulus) == 1 for j in range(modulus))
        weights = Counter()
        for p in primes:
            if scale < p < 2*scale:
                t = F(p, scale)
                weights[p % modulus] += log(p)*(t-1)**2*(2-t)**2
        vector = [float(weights[a]-F(scale, 30*phi)) for a in powers[:phi]]
        spectrum = [sum(x*exp(2j*pi*i*j/phi) for i, x in enumerate(vector)) for j in range(phi)]
        error = abs(sum(x*x for x in vector)-sum(abs(x)**2 for x in spectrum)/phi)
        assert error < 1e-10
    for size in (64, 128, 256):
        counts = Counter((9+12*j) % size for j in range(256))
        assert len(counts) == size//4 and len(set(counts.values())) == 1
        assert 0 not in counts
    # An arbitrary bad subset of further rows can be avoided by an initial offset.
    for bad in range(32):
        excluded = {bad, (bad+7) % 32, (bad+11) % 32, (bad+23) % 32}
        for unit in range(1, 32, 2):
            kept = [sum((unit*(base+3*j)) % 32 not in excluded for j in range(5))
                    for base in range(16)]
            assert 4*max(kept) >= 3*5
    print("transfer", 2, "character groups,", 3, "low words,", 32*16, "offset cases")


def panels():
    size, cut, guard = 2**35, 15, 121
    gap = guard*(size//(6*guard))
    clip, shift = 5*gap//2, 1_234_567
    for moved, residue in ((False, 1), (True, 3)):
        a, inc, diagonal = witnesses(size, cut, shift-residue, 3, 7,
                                     gap//128, 127*gap//128, guard, moved, spacing=4)
        assert all((a*x+shift) % 4 == residue for x in diagonal)
        assert inc % 4 == 0
        check_minor(size, cut, gap, clip, a, shift-residue, inc, 4*7, diagonal, True)


if __name__ == "__main__":
    arithmetic()
    contractions()
    coloring()
    transfer()
    panels()
