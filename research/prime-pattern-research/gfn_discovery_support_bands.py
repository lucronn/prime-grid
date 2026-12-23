"""Check a height- and progression-dependent small-sign survival model."""

from itertools import product
from math import gcd

from flint import arb, ctx
from gmpy2 import jacobi
import numpy as np


A = 1 << 24
K = 13 << 56
X = A*K
WIDTHS = (36, 40, 40, 80)


def projector():
    """Evaluate both the sparse progression and its full Dirichlet basis on small groups."""
    rng = np.random.default_rng(20261222317)
    checks = 0
    for a, stride, base in product((8, 16), (2, 4, 16, 256), (6, 24)):
        modulus = a*stride
        order = modulus//4
        units = np.array([[sign*pow(5, j, modulus) % modulus for j in range(order)]
                          for sign in (1, -1)])
        assert len(np.unique(units)) == modulus//2
        active = units % a == 1
        assert active.sum() == stride
        signs = (base, base-1, base+1, base**2+1)
        if base == 24:
            signs = (base, base-1, base**2+1)
        words = np.array(list(product((-1, 1), repeat=len(signs))))
        masks = np.array(list(product((0, 1), repeat=len(signs))))
        basis = np.prod(words[:, None, :]**masks, axis=-1)
        # An extremal normalized response selects a single compatible word per residue.
        choices = [rng.choice(np.flatnonzero(words[:, 0] == (-1)**k)) for k in range(stride)]
        profiles = np.eye(len(words), dtype=int)[choices]*len(words)
        coefficients = basis[choices]
        assert np.array_equal(coefficients @ basis.T, profiles)
        assert np.all(coefficients[:, 0] == 1)
        weights = np.zeros((len(words)-1, 2, order))
        weights[:, active] = coefficients[units[active]//a, 1:].T
        spectrum = np.fft.fft2(weights, axes=(-2, -1))/(2*order)
        assert np.abs(spectrum).sum(axis=(1, 2)).max() <= stride**.5+1e-10
        assert np.max(np.abs(np.fft.ifft2(spectrum, axes=(-2, -1))*(2*order)-weights)) < 1e-10
        for q in range(1+a, 1+4*modulus, a):
            if any(gcd(v, q) != 1 for v in signs):
                continue
            word = tuple(int(jacobi(v, q)) for v in signs)
            j, = np.flatnonzero((words == word).all(axis=1))
            k = (q//a) % stride
            actual = weights[:, units == q%modulus].ravel() @ basis[j, 1:]
            assert actual == profiles[k, j]-1
            if word[0] != (-1)**k:
                assert actual == -1
            checks += 1
    print("Finite progression checks", checks)


def bound(bits, initial):
    two, x = arb(2), arb(X)
    r = 1/two.sqrt()
    h = arb(initial)
    assert (h.exp()-1)/h < arb("1.00005")
    # Geometric moments sum the quadratic kernel majorant in the band index.
    mass = 1/(1-r)
    first = r*mass**2
    second = r*(1+r)*mass**3
    step = two.log()/2
    log_t = (40/h).log()
    angle = arb(20).atan()
    nontrivial = arb(0)
    for subset in range(1, 16):
        width = sum(w for i, w in enumerate(WIDTHS) if subset >> i & 1)
        log_f = (24+bits+width)*two.log()
        limit = (log_f-arb.pi().log()+(arb(3)/2).log())/2+arb("1.2")
        constant = 3*limit*(2*two.sqrt()).atan()+(limit+step)*log_t+log_t**2/4
        linear = (limit+step+log_t/2)*step
        kernel = (constant*mass+linear*first+step**2*second/4)/angle
        nontrivial += A*(1+r)*kernel/(2*x.sqrt()*x.log())
    trivial = 3*A/(2*x*x.log()*(1-x**-2))
    induced = 2*A/x
    strips = arb("1.00005")*h*mass+2*A/x
    squares = 2*A/x+mass/x.sqrt()
    powers = 3*A/(2*x.root(3)**2*(1-1/two.root(3)**2))
    log_error = arb(34)/(K-1)
    norm = arb(1 << bits).sqrt()
    total = (norm*(nontrivial+15*(trivial+induced))
             +15*(strips+squares+powers)+log_error)
    ratio = (2*total).exp()
    retained = 16*ratio/(15*ratio+1)
    print("Bits, h, log bound, max ratio and retained", bits, initial,
          *(v.str(16) for v in (total, ratio, retained)))
    return ratio


def budget(ratio, jobs):
    supply = 1_673_666
    minimum = jobs/(1+(ratio-1)*(supply-jobs)/supply)
    count = int(minimum.ceil().unique_fmpz())
    def cap(n):
        return n*ratio*supply/(supply+(ratio-1)*n)

    assert cap(count-1) < jobs < cap(count)
    assert 200*(jobs-count) < jobs
    crossing = jobs/(1-1/(199*(ratio-1)))
    print("Jobs, minimum, saved ceiling, % and .5% continuous supply crossing",
          jobs, count, jobs-count, round(100*(jobs-count)/jobs, 6), crossing.str(13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval checks")
    projector()
    with ctx.workprec(192):
        pilot = bound(8, ".000001")
        ratio = bound(8, ".00004")
        assert ratio < arb("1.06964") < pilot
        for spread in (arb(1), arb(333_192_839)/332_192_807):
            for jobs in (1_562_424, 1_578_221):
                budget(spread*ratio, jobs)
