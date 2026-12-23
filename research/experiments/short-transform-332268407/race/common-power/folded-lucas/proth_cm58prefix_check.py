"""Independent checks of the random-base Fourier and lifting arguments."""

from collections import Counter
from fractions import Fraction
from math import ceil, factorial, gcd, prod
from time import process_time

from proth_diffusion_model import ctx, fmpz, np


def observe(a, n, k, steps):
    return tuple((r % 2, 2*r//n) for r in (pow(a, k << j, n) for j in range(steps)))


def check_cosets(factors, k):
    """Direct Jacobi sampling compared to the mixture of local square cosets."""
    n = prod(p**e for p, e in factors)
    units = [a for a in range(1, n) if gcd(a, n) == 1]
    negative = [a for a in units if fmpz(a).jacobi(n) == -1]
    assert len(negative)*2 == len(units)
    representatives = {}
    for a in negative:
        signs = tuple(fmpz(a).jacobi(p) for p, _ in factors)
        representatives.setdefault(signs, a)
    assert len(representatives) == 2**(len(factors)-1)
    direct = Counter(observe(a, n, k, 3) for a in negative)
    square = Counter(observe(c*b*b % n, n, k, 3) for c in representatives.values() for b in units)
    assert square == {w: (1 << len(factors))*v for w, v in direct.items()}
    return len(negative)


def check_fourier(n, k, steps):
    """Reconstruct the entire joint law from the Fourier expansion on small rings."""
    units = [a for a in range(1, n) if fmpz(a).jacobi(n) == -1]
    assert units
    pairs = np.array([(x % 2)*2 + 2*x//n for x in range(n)])
    basis = np.fft.fft(np.eye(4)[pairs], axis=0)/n
    phases = np.exp((2j*np.pi/n)*np.arange(n))
    spectrum = np.zeros((n,)*steps, dtype=complex)
    actual = np.zeros((4,)*steps)
    for a in units:
        indices = [pow(a, k << j, n) for j in range(steps)]
        actual[tuple(pairs[indices])] += 1
        term = 1
        for x in indices:
            term = np.multiply.outer(term, phases[x*np.arange(n) % n])
        spectrum += term
    recovered = spectrum
    for _ in range(steps):
        recovered = np.tensordot(recovered, basis, axes=(0, 0))
    assert np.max(np.abs(recovered-actual)) < 1e-9
    for g in range(1, n+1):
        if n % g == 0:
            assert (np.abs(basis[g::g]).sum(axis=0) <= (1+np.log(n))/g).all()
    return actual.size


def check_lifts():
    """Force a unit derivative root with maximum multiplicity for four terms."""
    p = 17
    exponents = [2, 4, 8, 16]
    modulus = p**7
    weights = [pow(prod(d-e for e in exponents if e != d), -1, modulus) for d in exponents]

    def derivative(x, order, m):
        return sum(w*prod(range(d-order, d))*pow(x, d-1-order, m)
                   for d, w in zip(exponents, weights) if d > order) % m

    roots = [x for x in range(1, p) if derivative(x, 0, p) == 0]
    multiplicity = {a: next(j for j in range(1, 4) if derivative(a, j, p)) for a in roots}
    assert multiplicity[1] == 3
    result = []
    for t in range(1, 8):
        radius = p**ceil(t/3)
        for a, d in multiplicity.items():
            classes = {x % radius for x in roots if x % p == a}
            assert len(classes) <= d
        result.append(len(roots))
        if t < 7:
            children = (x+j*p**t for x in roots for j in range(p))
            roots = [x for x in children if derivative(x, 0, p**(t+1)) == 0]
    return result


def check_constants():
    # The upper bound on log(2) follows by the exponential series.
    assert sum(Fraction(694, 1000)**j/factorial(j) for j in range(8)) > 2
    assert 694*332_192_870 < 1000*((1 << 28)-2)
    lower = 1 << 25
    assert 4096**102 * lower**53 < (lower-1)**102
    assert lower**50 > 23_000_000**51
    assert 3*332_192_870 < 2*25*(23_000_000-1)
    assert 332_192_807 > 51*(6_000_000+341+500_000+1)
    assert 2*4096**2 == 1 << 25
    # Check h <= 23 ceil(floor(h/2)/11) at the end of the first period.
    assert all(h <= 23*ceil((h//2)/11) for h in range(2, 25))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_constants()
    cases = [([(17, 1)], 1), ([(17, 1), (41, 1)], 1), ([(17, 2), (41, 1)], 1),
             ([(17, 3)], 1), ([(29, 1), (37, 1)], 3)]
    print("Direct negative units", [check_cosets(factors, k) for factors, k in cases])
    print("Word probabilities checked", [check_fourier(n, k, t) for n, k, t in
                                          [(17, 1, 3), (29, 3, 3), (77, 1, 2), (175, 1, 2)]])
    print("Derivative roots after lifting", check_lifts())
    print("CPU seconds", process_time()-start)
