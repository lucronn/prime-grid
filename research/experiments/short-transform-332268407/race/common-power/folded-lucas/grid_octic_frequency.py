"""Measure the prime count and label moments by surrounding the top divisor frequencies."""
from collections import Counter
from itertools import combinations
from math import prod
from time import process_time

from flint import acb, arb, ctx, fmpz_poly

from grid_octic import R
from grid_octic_row import controls, divisors

T = 332_192_809
N = 6_072_399


def alias_bound(nodes, inner, sample, outer, log_maximum):
    a = (arb(inner)/arb(sample))**nodes
    b = (arb(sample)/arb(outer))**nodes
    return (a/(1-a)+b/(1-b))*(1 << log_maximum)


def check_geometry():
    # Extreme real parts on a circle under z=c+s*(1+w)/(1-w).
    for c, s, r, lower, upper in (
            (T-7, 16, arb("0.27"), T+3, T+20),
            (811, 10, arb(1)/3, 817, 830)):
        left = c+s*(1-r)/(1+r)
        right = c+s*(1+r)/(1-r)
        assert left < lower and right > upper
        print("Inner real intersections", left.str(12), right.str(12))
    # Production inner distances checked with tighter candidate bounds.
    assert 28*(1 << (8*29)) < 1 << (20+217)
    assert 16*(1 << (8*27)) == 1 << (3+217)
    assert 27*(1 << (8*27)) > 1 << (3+217)
    assert arb(27).log()/arb(2).log()+8*27-217 > arb("3.7")
    assert arb(28).log()/arb(2).log()+8*29-217 < arb("19.81")
    assert T+20-28 == T-8
    assert 3*(T+20) < 4*(T-8)
    assert T+20+8*1650 < 2*(T-8)
    assert (T-7)+16*19-8*R-4 < 64*8
    # Bound on |w z'(w) Phi'(z)/Phi(z)| for |w| <= 0.9 on the three circles.
    assert arb.pi()*2880*3*N*(T+20)/(2*(T-7)) < 2**38
    assert (T-7)+16*3 < T+12+30
    for moment, nodes in enumerate((56, 128, 208, 280)):
        error = alias_bound(nodes, "0.27", "0.5", "0.9", 38+64*moment)
        assert error < arb(1)/16
        print("Moment, number of conjugate-reduced queries, alias bound",
              moment, nodes//2+1, error.str(6))


def direct_sums(terms, z):
    """Unweighted ordinary divisor sum and its derivative, without an Euler product."""
    f = acb(0)
    dz = acb(0)
    inverse = 1/z
    for term in terms:
        phase = term*inverse
        sine, cosine = phase.sin_cos()
        f += cosine
        dz += phase*sine*inverse
    return f, dz


def product_ratio(pieces, z):
    """Independent local check on the derivative of the logarithm."""
    total = acb(0)
    factor = arb.pi()/(2*arb(2).log())
    for p, e in pieces.items():
        x = factor*arb(p).log()/z
        total += x*(x.cot()-(e+1)*(x*(e+1)).cot())/z
    return total


def moments(pieces, nodes=160):
    # R=93 controls. All prime labels are in (817,830) and all other zeros below 809.
    log2 = arb(2).log()
    m = prod(p**e for p, e in pieces.items())
    center = arb(m).log()/2
    terms = [arb.pi()*(arb(d).log()-center)/log2 for d in divisors(pieces)]
    assert len(terms) <= 256
    totals = [arb(0) for _ in range(4)]
    for j in range(nodes//2+1):
        w = arb("0.55")*acb(0, 2*arb.pi()*j/nodes).exp()
        z = 811+10*(1+w)/(1-w)
        f, dz = direct_sums(terms, z)
        assert not f.contains(0)
        ratio = dz/f
        if j in (0, nodes//4, nodes//2):
            assert ratio.overlaps(product_ratio(pieces, z))
        term = w*20/(1-w)**2*ratio
        if j not in (0, nodes//2):
            term *= 2
        label = (((z-8*93)*log2-arb(28).log())/8).exp()
        for index in range(4):
            totals[index] += term.real
            term *= label
    recovered = []
    for index, total in enumerate(totals):
        error = alias_bound(nodes, arb(1)/3, "0.55", "0.8", 15+20*index)
        # Difference between the approximate eighth root and each exact label.
        error += arb(2)**-50
        assert error < arb(1)/16
        enclosure = total/nodes+arb(0, error.upper())
        integer = enclosure.unique_fmpz()
        assert integer is not None
        recovered.append(int(integer))
    return recovered, len(terms)*(nodes//2+1)


def power_sum_roots(sums):
    """Use Newton's identities to locate up to three labels from their ordinary moments."""
    count = sums[0]
    assert 0 <= count < len(sums)
    coeffs = [1]
    for j in range(1, count+1):
        term, rem = divmod(-sum(coeffs[j-i]*sums[i] for i in range(1, j+1)), j)
        assert rem == 0
        coeffs.append(term)
    polynomial = fmpz_poly(list(reversed(coeffs)))
    return sorted(int(root) for root, exponent in polynomial.roots() for _ in range(exponent))


def scaled():
    table, _, _ = next(controls())
    for v, (pieces, prime) in table.items():
        for p, e in pieces.items():
            x = (e+1)*arb(p).log()/(2*arb(2).log())
            if prime:
                assert 817 < x < 830
            else:
                assert x < 809
    assert len(set().union(*(set(c) for c, flag in table.values()))) == 8
    assert arb.pi()*400*3*5*830/(2*811) < 2**15
    assert (811+10*9-8*93-4) < 20*8
    calls = visits = positive = 0
    for length in range(len(table)+1):
        for subset in combinations(table, length):
            expected = sorted(v for v in subset if table[v][1])
            pieces = sum((table[v][0] for v in subset), Counter())
            sums, used = moments(pieces)
            assert sums == [sum(v**i for v in expected) for i in range(4)]
            assert power_sum_roots(sums) == expected
            visits += used
            calls += 1
            positive += int(bool(expected))
    print("R=93 batches, prime-containing, cosine terms", calls, positive, visits)
    print("Five-label batch, four integer moments, recovered prime labels", sums,
          power_sum_roots(sums))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    check_geometry()
    scaled()
    print("CPU seconds", round(process_time()-start, 3))
