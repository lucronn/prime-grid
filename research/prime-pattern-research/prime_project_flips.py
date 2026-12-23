"""Sensitivity of an ordinary half-cube parity to hidden anchor bits."""

from cmath import exp
from fractions import Fraction as F
from itertools import combinations
from math import comb, pi

from prime_cube_compact import EPS, density, prefix_data, primes_through, trial
from prime_project_arms import Q, polynomial, sign


def bounds():
    for row in prefix_data(primes_through(2**20)):
        pass
    low, high = density(row)
    n = Q//2
    h = high*(1+EPS)
    poly, scale = polynomial(row, 6)
    odd = (1-F(sign(poly, n), scale))/2-F(1, 2**35)
    assert odd > F(".296517")
    false = F(".000001")
    pair = n*(n-1)*(h*h+F("1.415")*h/2**42)
    lag = F("32.01")*high**2
    assert 2*F("4.0001")**2+F(1, 2**100) < F("32.01")
    assert pair < F(".202321")
    error = odd-pair-2*n*lag-false
    print("true odd lower, off diagonal, same slot, flip error, queries",
          *map(float, (odd, pair, 2*n*lag, error, 2*error*166_096_854)))
    assert error > F(".09418")
    # Product of singular factors for a nonzero lag below K.
    log_hi = 28*F(".69315")
    ratio = F("1.782")*(log_hi+1/(2*log_hi))/F("24.69")
    assert low*332_192_808*F(".69314") > F("24.69")
    tail = F(166_096_854, 28*(2**28-1))
    assert ratio/(1-tail) < F(3, 2)
    mean = n*low*(1-EPS)
    gap = F(1, 2)-mean
    assert 0 < gap and mean < h*n
    best = (error, 1)
    for b in range(1, 21):
        diag = n*(h+(3**b-1)*lag*F(3, 2))/2**b
        variance = pair+diag-mean**2
        gain = variance/(2*gap)
        bound = odd-gain-false
        if bound > best[0]:
            best = (bound, b)
        if b in (1, 4, 8, 10, 11, 12, 13, 14, 16, 20):
            print("hidden, variance, gain cap, error floor", b, float(variance),
                  float(gain), float(max(error, bound)))
    print("best among these count bounds", best[1], float(best[0]))
    eps = F(1, 2**42)
    lo = low*(1-EPS)
    near = n*(22+comb(22, 2))
    twice = n*(n-1)*(2*h**2-lo**2+2*h*eps**2)+near*F("1.415")*h*eps
    assert twice < pair
    print("two-shift off diagonal, excess over squared mean proxy, fixed-period error",
          float(twice), float(twice-mean**2), float(odd-twice-3*n*lag*F(3, 2)-false))
    root = F("0.00000106")
    assert root**2 > 3*lag
    for b in (12, 20, 24, 30, 32):
        # A shared shift at the first bit. Average the loss over the XOR weight.
        expansion = F("1.208")**b
        diag = n*(h/2**b+F(3, 2)*lag+eps*root*expansion)
        gain = (twice+diag-mean**2)/(2*gap)
        print("common shift, bits, improvement cap, error floor", b, float(gain),
              float(odd-gain-false))
    singular = 1-F(1, 2**32)+F("1.21")*(F(".474")*F(comb(64, 32), 4**32)+F(".00121"))
    assert singular < F("1.05845")
    refined = n*(h/2**32+lag*singular+eps*root*F("1.208")**32)
    refined_gain = (twice+refined-mean**2)/(2*gap)
    assert refined < F(".000001636")
    print("32 omitted, refined diagonal, gain cap, error floor",
          float(refined), float(refined_gain), float(odd-refined_gain-false))


def conditional_checks():
    checks = comparisons = 0
    for bits in (3, 4, 5):
        size = 1 << bits
        offsets = (0, 3, 7, 8)
        for origin in (3, 11, 23, 49):
            counts = [sum(trial(origin+6*(a+j)+4) for j in offsets) for a in range(size)]
            for hidden in range(1, size):
                simultaneous = diagonal = total_sq = total_err = count_sq = 0
                completions = 1 << hidden.bit_count()
                for fixed in range(size):
                    if fixed & hidden:
                        continue
                    cell = [a for a in range(size) if a & ~hidden == fixed]
                    assert len(cell) == completions
                    odd = sum(counts[a] % 2 for a in cell)
                    count = sum(counts[a] for a in cell)
                    total_err += min(odd, completions-odd)
                    total_sq += count*count
                    count_sq += (20*count-9*completions)**2
                    for a in cell:
                        for b in cell:
                            simultaneous += counts[a]*counts[b]
                            diagonal += a == b
                            assert not (a ^ b) & ~hidden
                    for a, b in combinations(cell, 2):
                        assert (counts[a] % 2 != counts[b] % 2) >= (
                            counts[a] % 2+counts[b] % 2-2*counts[a]*counts[b])
                        comparisons += 1
                assert diagonal == size and total_sq == simultaneous
                gain = sum(c % 2 for c in counts)-total_err
                assert 40*completions*gain <= count_sq
                differences = {b-a for a in range(size) for b in range(size) if not (a ^ b) & ~hidden}
                assert len(differences) <= 3**hidden.bit_count()
                checks += 1
    print("conditional panels, pairs", checks, comparisons)


def transfer_checks():
    checks = unpermuted = double = 0
    for length in (8, 16, 32):
        width = length-1
        draw = (0, 1, 3, 3, width-2)
        bias = max(abs(sum(exp(1j*pi*f*j/length) for j in draw)/len(draw)-
                       sum(exp(1j*pi*f*j/length) for j in range(width))/width)
                   for f in range(2*length))
        diff = [draw.count(d)*width-len(draw) for d in range(width)]
        longer = max(abs(sum(exp(1j*pi*f*j/(2*length))*v for j, v in enumerate(diff)))
                     for f in range(4*length))/(width*len(draw))
        for mask in range(1, length):
            for start in (7, 13, 31):
                x = [trial(start+6*a) for a in range(length)]
                y = [trial(start+6*a+12) for a in range(length+width)]
                def avg(deltas, flip):
                    return F(sum(x[a]*y[(a ^ flip)+d] for a in range(length) for d in deltas),
                             length*len(deltas))
                exact = avg(draw, mask)
                swapped = F(sum(x[b ^ mask]*y[b+d] for b in range(length) for d in draw),
                            length*len(draw))
                assert exact == swapped
                delta = abs(exact-avg(range(width), mask))
                assert float(delta)**2 <= bias*bias*sum(x)*sum(y)/length**2+1e-15
                unpermuted += exact != avg(draw, 0)
                checks += 1
                if start == 7:
                    extended = [trial(start+6*a+12) for a in range(length+2*width)]
                    delta2 = sum(x[b ^ mask]*extended[b+i+j]*u*v for b in range(length)
                                 for i, u in enumerate(diff) for j, v in enumerate(diff))
                    delta2 /= length*(width*len(draw))**2
                    assert delta2**2 <= longer**4*sum(x)*sum(extended)/length**2+1e-15
                    double += 1
    assert unpermuted
    print("permutation comparisons, ignoring the flip changed, two differences",
          checks, unpermuted, double)


if __name__ == "__main__":
    conditional_checks()
    transfer_checks()
    bounds()
