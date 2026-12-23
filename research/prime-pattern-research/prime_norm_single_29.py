"""Small exact checks for the signed, single-count selector modulo 29."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, isqrt, prod

from prime_norm_prefix import H, L, LOSS
from prime_norm_split import floor, log_up
from probe import HI, LO, exp_upper


K = H//2
Y = 2**25
SLOTS = 4*L
BINS = 16
EPS = F(".0012")
ROUND = F(1, 2**100)


def chain():
    assert pow(2, 28, 29) == 1 and pow(2, 14, 29) != 1 and pow(2, 4, 29) != 1
    collisions = [r for r in range(1, 58) if pow(2, r-1, 29) == 1]
    assert collisions == [1, 29, 57]
    for x in range(29):
        two = x*x % 29
        three = two*x % 29
        six = three*three % 29
        seven = six*x % 29
        fourteen = seven*seven % 29
        assert 1-fourteen*fourteen % 29 == (x == 0)


def masses(weights, top):
    """Bound unordered products by ordered tuples divided by factorial."""
    bins = len(weights)
    row = [F(1)]+[F(0)]*(bins-1)
    result = [F(1)]
    for size in range(1, top+1):
        row = [sum(row[i]*weights[s-i] for i in range(s+1))/size
               for s in range(bins)]
        result.append(sum(row))
    return result


def toy():
    ps = (7, 13, 19, 31, 37, 43, 61)
    assert all(p % 3 == 1 and all(p % d for d in range(2, isqrt(p)+1)) for p in ps)
    bits, bins = 20, 8
    index = {p: ((p**bins).bit_length()-1)//bits for p in ps}
    weights = [sum((F(1, p) for p in ps if index[p] == j), F(0)) for j in range(bins)]
    upper = masses(weights, 4)
    direct = [F(1)]
    total = last = 0
    for size in range(1, 5):
        ordered = 0
        for tup in product(ps, repeat=size):
            total += 1
            s = sum(index[p] for p in tup)
            if s < bins:
                ordered += F(1, prod(tup))
                last += s == bins-1
        assert ordered/factorial(size) == upper[size]
        short = [prod(tup) for tup in combinations(ps, size) if prod(tup) < 2**bits]
        direct.append(sum(F(1, d) for d in short))
        assert direct[-1] <= upper[size]
        # Upper bound the square root by the radicand at the next bit.
        weighted = sum(F(bits+256, d*(bits+256-d.bit_length())) for d in short)
        assert weighted <= direct[-1]+F(".69316")*direct[-2]
    assert last > 0
    print("ordered tuples, lost by early truncation", total, last)


def physical():
    # One split class mod 3 under Dirichlet GRH.
    ell, pi = 25*LO, F("3.14")
    error = 1/(8*pi)+(1/(4*pi)+6/ell+(1/(2*pi)+3/ell)*2*HI)/ell
    assert error < F(".11")
    assert F(".11")*(3*25*HI+4)/isqrt(Y) < EPS
    assert F(".11")*(4*(25*HI)**2+8*25*HI+16)/(isqrt(Y)*LO) < 1
    assert F(".11")*(3*K*HI+4)/2**100 < F(1, 10**9)
    assert K//BINS > 200
    assert K+256 < 256*810**2 and HI+F(810, K) < F(".69316")
    assert 400-2*129 > 120 and K+400-128-2*80_000_000 > 120
    weights = [log_up(F(K, 25*BINS))/2+EPS]
    weights += [log_up(F(j+1, j))/2+F(1, 10**9) for j in range(1, BINS)]
    upper = masses(weights, 15)
    print("bin upper masses at 13, 14, 15", *map(float, upper[13:]))
    base = 31*exp_upper(EPS+F(1, Y))*(1+ROUND)/(5*LO)
    c0 = base/isqrt(K//2+128)
    covered = sum(upper[t]+F(".69316")*upper[t-1] for t in (14, 15))
    squarefree = SLOTS*c0*covered/comb(29, 14)
    repeated = SLOTS*(F(1, 2**64)+F(3, 2*Y**2)+base/(isqrt(80_000_000)*Y)+ROUND)
    extra = squarefree+repeated
    print("squarefree, repeated, total per 4L", *map(float, (squarefree, repeated, extra)))
    assert extra < F(".0103")
    return F(".0103")


def policy(extra):
    widths = (2_676_000, 1_338_000, 1_338_000)
    u, v, c = F(".2811038975"), F(".2811039304"), F(".0790194197")
    suffix = 0
    for n in reversed(widths):
        presence = n*u/L-comb(n, 2)*c/L**2
        false = n*extra/SLOTS
        pair = false*(n-1)*v/(2*L)+ROUND
        loss = F(28, 27)*pair
        assert 1-presence-false+loss > 0
        suffix = presence+(1-presence)*suffix-false*suffix-loss*(1-suffix)
    # The shared routine also reserves 2^-80 for a randomized-wheel sampler.
    assert suffix-LOSS-F(1, 2**80) == floor(widths, extra, "ordered", (u, v, c), 29)
    net = suffix-LOSS-F(".000020731")
    assert net > F(".50216")
    print("scaled extra, net", float(sum(widths)*extra/SLOTS), float(net))


if __name__ == "__main__":
    chain()
    toy()
    policy(physical())

