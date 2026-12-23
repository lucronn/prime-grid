"""One-sided polynomial tests with arbitrary local functions on both words."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, prod

import numpy as np
from flint import arb, ctx

from quadratic_line_cubes import B, EXCEPTION_MASS
from quadratic_line_triple_sum import split_mass


AXIS = 41_146_376
LEAVES = 2**23
TOL = 1e-8


def kernel_bound(j, v):
    """Two disjoint marked pairs or all paths of a symmetric two-state matrix."""
    rho = (1+v+((1-v)**2+4*v*v).sqrt())/2
    forced = 8*(j-1)**2*v**4*(1+v)**(2*j-3)
    free = 4*rho**(2*j)
    return forced if forced < free else free


def frequency_bin(j, degree):
    denominator = 4**(degree+1)
    repeats = AXIS//(2*j+2)
    v = (-arb(repeats)/denominator).exp()
    coeff = arb(".251")*3**min(4, (j-1)//25)*arb(2)**(1-j)
    run = coeff*kernel_bound(j, v)*(arb(1)/denominator).exp()
    simple = (-arb(AXIS//(2*j))/denominator).exp()
    crude = coeff*2*(1+simple)**(2*j)
    if 2*j*simple < 1:
        crude *= (2*j*simple)**2
    return run, crude


def main_term(w, b=25):
    lower, upper = split_mass(w)
    # A prime dividing A need not have two roots. Omit it.
    if b > 25:
        lower -= split_mass(b)[1]
    mu = 1/(1+lower-2*arb(EXCEPTION_MASS.numerator)/EXCEPTION_MASS.denominator)
    assert upper/(1-arb(2)/B) < 2 and mu < arb(".5004")
    return mu


def prices():
    # Local cancellation, a nonzero local difference and two frame norms.
    assert 81*Q(1, 2*B**2) < Q(1, 2**44)
    c = Q(2*B, B-2)
    assert c < 3 and 2*c*c+c**4/B < 9
    assert 4*Q(".5004")**4*(1+Q(1, 2**42)) < Q(".251")
    assert AXIS-4*160 > 100
    assert (1+11*2+3*4)*Q(".5004")**4 < 4
    assert main_term(68) < arb(".5004")
    bad = frequency_bin(4*68, 8)[0]
    assert bad > 1
    print("Degree eight first common bad bin log2", (bad.log()/arb(2).log()).str(10))
    for degree, b, w in ((5, 25, 80), (6, 28, 160), (7, 25, 120), (7, 28, 120)):
        mu = main_term(w, b)
        runs = crude = arb(0)
        for j in range(b+1, 4*w+1):
            run, plain = frequency_bin(j, degree)
            runs += run
            crude += plain
        # Constant term removed, at most 2^(4w) active rational frequencies.
        g = arb(2)/(2**b-2)
        peak = (1+arb(2)**-100)*g*(1+g)*mu**2
        diagonal = peak*LEAVES
        unit = arb(AXIS//(4*w))/4**(degree+1)
        worst = 4*arb(2)**(4*w)*(-unit).exp()
        row = 4*2*(4*w)*(-unit).exp()*(1+(-unit).exp())**(4*w)
        cost = LEAVES*runs.sqrt()
        cap = mu+diagonal+cost
        print("Degree, omission, level and log2 bounds (worst, row, plain, runs)",
              degree, b, w, *((x.log()/arb(2).log()).str(11) for x in (worst, row, crude, runs)))
        restricted = mu+peak*arb(LEAVES).sqrt()+cost
        print("Mean, diagonal, other, cap, without arbitrary row signs",
              *(x.str(13) for x in (mu, diagonal, cost, cap, restricted)))
        assert restricted < arb(".5")
        assert (cap < arb(".5")) == (w > 80)


def transition_controls():
    stats = Counter()
    for j in range(2, 7):
        for v in (arb(".2"), arb(".45"), arb(".8")):
            total = arb(0)
            for word in range(2**(2*j+1)):
                mask = (1 << (j-1))-1
                if not word & mask or not (word >> j) & mask:
                    continue
                runs = (word & ~(word >> 1) & ((1 << (2*j))-1)).bit_count()
                exponent = word.bit_count()+runs
                assert exponent >= 4
                total += 2*v**exponent
                stats["weighted paths"] += 1
            assert total < kernel_bound(j, v)
    for q in range(3, 65, 2):
        j = q.bit_length()
        for a in range(1, q):
            digits = 2*j+2
            residues = [a*pow(2, i, q) % q for i in range(digits+2)]
            bits = [2*r//q for r in residues]
            trans = [int(s != t) for s, t in zip(bits, bits[1:])]
            assert any(trans[:j-1]) and any(trans[j:2*j-1])
            charge = true = 0
            for i in range(digits):
                charge += trans[i]*(2-trans[i+1])
                true += 1-cos(2*pi*residues[i]/q)
                assert true+1+TOL >= charge
                stats["missing boundary"] += true+TOL < charge
                stats["prefixes"] += 1
            stats["fractions"] += 1
    assert stats["missing boundary"]
    print("Binary prefix checks", dict(stats))


def local_controls():
    stats = Counter()
    for p in (7, 11, 17, 23, 31, 41, 47):
        g = Q(2, p-2)
        for diff in range(p):
            actual = sum(g**(2*((i != 0)+((i-diff) % p != 0))) for i in range(p))
            predicted = 2*g*g+(p-2)*g**4 if diff else 1+(p-1)*g**4
            assert actual == predicted
            stats["cancellations"] += diff == 0
            stats["local residues"] += 1
    for p, q in ((5, 7), (7, 11), (11, 17)):
        grid = np.arange(p*q)
        shifts = [(2/prime-((grid % prime) < 2))/(1-2/prime) for prime in (p, q)]
        a, b = shifts
        g, h = 2/(p-2), 2/(q-2)
        unscaled = (1+a+b)**2
        assert np.allclose(unscaled, 1+g+h+(1+g)*a+(1+h)*b+2*a*b)
        spec = np.fft.fft(unscaled)/(p*q)
        for i, value in enumerate(spec):
            cap = 1+g+h if i == 0 else 2*g*h
            if i and i % q == 0:
                cap = g*(1+g)
            if i and i % p == 0:
                cap = h*(1+h)
            assert abs(value) <= cap+TOL
            stats["CRT coefficients"] += 1
    print("One-prime square checks", dict(stats))


def gowers(theta, bits, order):
    return prod(1-(1-cos(2*pi*2**(i+order-1)*theta))/2**order
                for i in range(bits))**(1/2**order)


def gram_controls():
    rng = np.random.default_rng(20261218)
    stats = Counter()
    frequencies = (Q(1, 3), Q(2, 3), Q(1, 5), Q(4, 5))
    coefficients = np.array([.13+.14j, .13-.14j, -.2+.04j, -.2-.04j])
    diffs = defaultdict(list)
    for i, u in enumerate(frequencies):
        for j, v in enumerate(frequencies):
            diffs[(u-v) % 1].append((i, j))
    for rb, cb, degree in ((2, 2, 1), (4, 3, 1), (4, 3, 2)):
        x = np.arange(2**rb)
        y = np.arange(2**cb)
        monomials = [m for m in x if int(m).bit_count() <= degree]
        features = ((x[:, None] & monomials) == monomials).astype(int)
        for trial in range(12):
            tests = []
            for level in range(3):
                weights = rng.integers(0, 2, (len(monomials), len(y)))
                local = (x == 2**rb-1) if not trial else rng.integers(0, 2, len(x))
                tests.append((features @ weights+local[:, None]) % 2)
            if trial % 3 == 0:
                tests[-1] = tests[0]
            outcome = 2*tests[0]+np.where(tests[0], tests[1], tests[2])
            depth = 2+trial % 2
            if depth == 3:
                outcome = 2*outcome+tests[0]
            assert np.all(sum((outcome == j).astype(int) for j in range(2**depth)) == 1)
            for leaf in range(2**depth):
                row = x ^ int(rng.choice(x))
                col = y ^ int(rng.choice(y))
                path = [tests[0], tests[1] if leaf >> (depth-1) else tests[2]]
                if depth == 3:
                    path.append(tests[0])
                translated = [t[np.ix_(row, col)] for t in path]
                observed = (outcome[np.ix_(row, col)] == leaf).astype(float)
                expansion = np.zeros_like(observed)
                for subset in range(1 << depth):
                    term = np.ones_like(observed)
                    for i, test in enumerate(translated):
                        bit = depth-1-i
                        if subset >> bit & 1:
                            term *= 1-2*(test ^ (leaf >> bit & 1))
                    expansion += term / 2**depth
                assert np.array_equal(expansion, observed)
                # Only a matched pair of the same sign removes arbitrary row functions.
                hit = term
                if trial % 2:
                    restricted = [t ^ t[:, :1] for t in translated]
                    hit = np.prod([1-(t ^ (leaf >> (depth-1-i) & 1))
                                   for i, t in enumerate(restricted)], axis=0)
                xx = np.exp(2j*np.pi*np.outer(x, list(map(float, frequencies))))
                yy = np.exp(2j*np.pi*np.outer(y*len(x), list(map(float, frequencies))))
                table = (xx*coefficients) @ yy.T
                exact = abs((table*hit).mean())**2
                energy = np.mean(abs((table*hit).mean(axis=1))**2)
                assert exact <= energy+TOL
                frame = np.linalg.norm(yy, 2)**2/len(y)
                diagonal = other = 0
                for delta, terms in diffs.items():
                    phases = np.exp(2j*np.pi*float(delta)*x)
                    ag = (hit.T*phases) @ hit / len(x)
                    mg = sum(coefficients[i]*coefficients[j].conjugate()*
                             np.outer(yy[:, i], yy[:, j].conjugate()) for i, j in terms)
                    value = (ag*mg).mean()
                    if not delta:
                        diagonal = value.real
                        assert diagonal <= frame*max(abs(coefficients))**2*(hit**2).mean()+TOL
                        continue
                    uniform = gowers(float(delta), rb, degree+1)
                    assert abs(ag).max() <= uniform+TOL
                    pair_norm = sum(abs(coefficients[i]*coefficients[j])**2 for i, j in terms)**.5
                    assert np.mean(abs(mg)**2)**.5 <= frame*pair_norm+TOL
                    assert abs(value) <= frame*uniform*pair_norm+TOL
                    other += value
                    stats["difference matrices"] += 1
                assert abs(diagonal+other-energy) < TOL
                stats["nonzero off diagonal"] += abs(other) > TOL
                stats["leaves"] += 1
    assert stats["nonzero off diagonal"]
    print("Adaptive Gram checks", dict(stats))


def negative_controls():
    # A nonunit step can make all column frequencies coincide.
    q = 5
    for step in (1, 2, 5):
        frame = np.exp(2j*np.pi*step*np.outer(np.arange(128), np.arange(q))/q)
        norm = np.linalg.norm(frame, 2)**2/128
        assert (norm <= 1+q*q/128+TOL) == (step != q)
    failures = leaf_failures = 0
    for bits in range(3, 14):
        x = np.arange(2**bits)
        phase = np.exp(2j*np.pi*x/3)
        arbitrary = np.where(phase.real > 0, 1, -1)
        failures += abs((phase*arbitrary).mean()) > gowers(1/3, bits, 2)+TOL
        indicator = (1+arbitrary)/2
        leaf_failures += abs((phase*indicator**2).mean()) > gowers(1/3, bits, 2)+TOL
    assert failures and leaf_failures
    print("Nonunit frame, unrestricted product and arbitrary leaf failures",
          1, failures, leaf_failures)


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(128):
        prices()
        transition_controls()
    local_controls()
    gram_controls()
    negative_controls()
