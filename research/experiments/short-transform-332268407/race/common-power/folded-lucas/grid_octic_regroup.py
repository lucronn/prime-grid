"""Powering with rational formulas that may change label groups at every step."""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_octic import R, value
from grid_octic_characters import count_classes, cubic_symbol, reciprocal_roots
from grid_octic_powers import scaled
from grid_octic_strips import screen

BITS = 332_192_809
FRAMES = 8*R+1
MEDIAN = 4_457_949
VOLUMES = (674221, 674605, 675389, 674604, 675294, 674964, 674978, 673467, 674877)


def classes(base):
    return [t for t in range(9) if value(t) % 9 == 1 and (base == 14 or t % 3 != 1)]


def scaled_signs():
    """Check the formulas for both bases, including all possible rotations of omega."""
    cases = hits = 0
    protected = Counter()
    tested_states = Counter()
    for r in range(27, 97, 3):
        for v, n in scaled(r).items():
            t = v << r
            x, y = 1-4*t**3+5*t**4, t*t*(t-2)**2
            _, omega = reciprocal_roots(t, n)
            assert (x+y*(1+2*omega)) % n == 0
            assert cubic_symbol(omega, x, y) == (n-1)//3 % 3
            assert cubic_symbol(2, x, y) == 2*(t % 3 == 1)
            assert cubic_symbol(7, x, y) == int(t % 3 != 1)
            prime = bool(fmpz(n).is_prime())
            for base in (7, 14):
                assert (pow(fmpz(base), (n-1)//2, fmpz(n)) == n-1) == prime
                e = cubic_symbol(base, x, y)
                if prime:
                    assert pow(fmpz(base), (n-1)//3, fmpz(n)) == pow(omega, e, n)
                if t % 9 not in classes(base):
                    continue
                assert e and n % 9 == 1
                torsion = {sign*pow(omega, i, n) % n for sign in (-1, 1) for i in range(3)}
                assert len(torsion) == 6
                z = base
                for _ in range(8*r+1):
                    assert z not in torsion
                    z = z*z % n
                tested_states[base] += 8*r+1
                protected[base] += 1
            cases += 1
            hits += int(prime)
    assert (cases, hits) == (785, 12)
    print("Euler controls per base, primes", cases, hits)
    print("Protected labels and states by base", dict(protected), dict(tested_states))


def fit(labels, states, moduli):
    """Mixed-modulus Newton interpolation, including labels with common prime factors."""
    x = fmpz_poly([0, 1])
    poly = fmpz_poly([0])
    basis = fmpz_poly([1])
    for v in labels:
        n = moduli[v]
        coefficient = (states[v]-int(poly(v)))*pow(int(basis(v)), -1, n) % n
        poly += coefficient*basis
        basis *= x-v
    assert all(poly(v) % moduli[v] == states[v] for v in labels)
    return poly


def path_test():
    """Run 744 squarings with overlapping, periodically realigned groups."""
    r = 93
    moduli = scaled(r)
    labels = [459, 753, 375, 921, 39, 81, 109, 123, 165, 207, 235, 249]
    assert gcd(moduli[459], moduli[753]) == 153841
    assert all((v << r) % 9 in classes(7) for v in labels)
    assert all(gcd(v-w, moduli[v]) == 1 for v in labels for w in labels if v != w)
    f = value(fmpz_poly([0, 1 << r]))
    assert f.factor()[1] == [(f, 1)]
    states = dict.fromkeys(labels, 7)
    groups = [labels[i:i+4] for i in range(0, len(labels), 4)]
    polynomials = [fit(group, states, moduli) for group in groups]
    exact = exceptions = shared = 0
    last_exit = dict.fromkeys(labels, 0)
    largest_gap = 0
    for step in range(1, 8*r+1):
        previous = {v: poly for group, poly in zip(groups, polynomials, strict=True) for v in group}
        states = {v: int(previous[v](v)**2 % moduli[v]) for v in labels}
        if step % 7 == 0:
            labels = labels[2:]+labels[:2]
        groups_new = [labels[i:i+4] for i in range(0, len(labels), 4)]
        polynomials_new = [fit(group, states, moduli) for group in groups_new]
        for old, before in zip(groups, polynomials, strict=True):
            for new, after in zip(groups_new, polynomials_new, strict=True):
                common = set(old).intersection(new)
                if not common:
                    continue
                difference = before**2-after
                if not difference:
                    exact += 1
                    continue
                assert difference.degree() < f.degree()
                exceptions += 1
                for v in common:
                    largest_gap = max(largest_gap, step-last_exit[v])
                    last_exit[v] = step
                # Check each regrouping and a sample of stationary transitions.
                if step % 7 and step not in (9, 10, 11, 8*r):
                    continue
                determinant = f.resultant(difference)
                assert determinant and determinant % prod(moduli[v] for v in common) == 0
                shared += int({459, 753}.issubset(common))
        groups, polynomials = groups_new, polynomials_new
    assert shared and exact and exceptions
    assert all(pow(7, 1 << (8*r), moduli[v]) == states[v] for v in labels)
    print("Exact edges, exceptional edges, checked with common factor, max gap",
          exact, exceptions, shared, largest_gap)


def minimum(n, width, window, charge):
    """Certified lower bounds via ball arithmetic. Width is M and charge is in T-bit slots."""
    epsilon = arb(8)/(BITS*width)
    q = (arb(n)/(width*window)).sqrt()
    root3 = arb(3).sqrt()
    root2 = arb(2).sqrt()
    penalty = (root3-root2)*(window/2+window*epsilon)+2*root2
    k = window*root3-penalty
    occurrences = (2*q*(k*FRAMES-window**2*root3)-arb(window*n)/width)/(3*window)
    words = charge*occurrences/FRAMES
    years = words*FRAMES*BITS/(8*320_000_000_000*31_557_600)
    return occurrences, words, years


def peak(base):
    """Find the first common integer that outgrows any full-width degree-five formula."""
    log2 = arb(2).log()
    cap = BITS+arb(6).log()/log2+5*(R+arb(28).log()/(8*log2))
    height = arb(base).log()/log2
    step = 0
    while height < cap:
        height *= 2
        step += 1
    assert height > cap and step == 28
    capacity = 8*(height+cap+1)/BITS
    maximum = 31 if base == 7 else 37
    assert maximum < capacity < maximum+1
    groups = (MEDIAN+maximum-1)//maximum
    terabytes = arb(12*groups*BITS)/(8*10**12)
    print("First oversized power, labels per formula, formulas, decimal TB",
          step, maximum, groups, terabytes.str(10))


def budgets():
    ctx.prec = 128
    assert BITS == 8*R+217
    h_min = ((arb(7).log()/arb(2).log())-1)/8
    assert 2**32*h_min > 13*BITS/8
    assert 2**40*h_min > 5*734*BITS/8
    assert 3*(BITS/4+29*(1 << 19))+1 < BITS
    assert 3*(arb("0.333")*BITS+29*1467)+1 < BITS
    assert 3*arb("0.665")*BITS+1 < 2*BITS-1650
    assert 2**28 > arb("0.665")*BITS
    assert 8*(R+2) < BITS
    assert arb(MEDIAN*BITS)/(8*arb("12.03")*10**12) > 15
    assert arb(MEDIAN*BITS)/(2*arb("12.03")) < 2**46
    assert 5*(R+1)+BITS+3+1 < 13*BITS/8
    for base in (7, 14):
        peak(base)
        total = sum(VOLUMES[t] for t in classes(base))
        required = total+MEDIAN-sum(VOLUMES)
        print("Base, protected classes, all and minimum in median batch", base,
              classes(base), total, required)
        for n in (total, required):
            rows, words, years = minimum(n, 13, 32, 12)
            print("Degree 5 templates, entries, mean T-bit words, write years",
                  rows.str(14), words.str(10), years.str(9))
            if n == total or base == 14:
                assert years > 1
            # For M=4.01u, the expression for u*entries is increasing in u.
            charge = arb("1.33")
            _, general, _ = minimum(n, arb("4.01")*charge, 40, charge)
            scalar = arb("0.666")*(FRAMES-28)/FRAMES*(arb(n)/28).sqrt()
            assert scalar > general > arb("94.96") and MEDIAN/general < 47_000
            print("All fixed formats, mean words, median/words",
                  general.str(10), (MEDIAN/general).str(10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    with redirect_stdout(StringIO()):
        _, final = screen()
    assert count_classes(final) == VOLUMES
    del final
    print("Full survivor counts by t mod 9", VOLUMES)
    scaled_signs()
    path_test()
    budgets()
    print("Python CPU seconds", round(process_time()-start, 3))
