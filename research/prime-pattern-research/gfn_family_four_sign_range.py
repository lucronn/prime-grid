"""Recount the real quadratic grid under separate and coupled Gaussian carry bounds."""

from array import array
from math import gcd, isqrt

import numpy as np
from flint import arb, ctx, fmpz

import gfn_family_four_dual_norm as grid
from gfn_family_four_paired_power import N, Q, gaussian_guard, orbit_fits, root_action


HIGH = 973_000
WIDTH = 5413
PAIRED = 7695
BASE_JOBS = 1_540_626


def bounds():
    grid.certified_bounds()
    assert N == grid.M//2 and gaussian_guard() == PAIRED
    p = arb(1)/65536
    t = arb(204)/10000
    k = 2*arb(3).sqrt()
    tilt = 2/(1+(-t*k).exp())
    block = t*t/(2*(1-3*t*t/4))+4*k*t*(p*tilt)**2/(1-t*k/4)
    union = arb(4*N*((1 << 20)+683)).log()+4*k*t+N*p*(tilt-1)+(N//8)*block
    budget = arb(2)/10**11
    threshold = (union-budget.log())/t
    loss = (union-t*WIDTH).exp()
    assert WIDTH-1 < threshold < WIDTH and loss < budget
    print("Independent threshold, width, loss", threshold.str(18), WIDTH, loss.str(13))

    # D^2 >= r^32/2. Both guards imply r < HIGH. Then R < 2 HIGH^8.
    assert (1000*WIDTH)**2*HIGH**32 > 2*(995*Q)**2
    assert HIGH <= 992960
    assert arb(16).log()+2*grid.M*arb(2*HIGH).log() < 99_999_999*arb(10).log()
    radius = 2*HIGH**8
    norm = arb(radius)/grid.H_MIN**8
    assert norm < 1 and 3*Q*norm**3/(1-norm) < arb(2)**-100
    assert arb(2)**-19+arb(2)**-100 < p/2
    # Every old spectral entry satisfies the new independent guard.
    assert 1000*(WIDTH*grid.UPPER**2+N*(2*radius+1)) < 995*Q
    print("Maximum reciprocal norm, two-term remainder", norm.str(10),
          (3*Q*norm**3/(1-norm)).str(10))


def orbit_test():
    """Compare grouped edges with direct squares of signed radix products."""
    rng = np.random.default_rng(20261223440)
    checked = fixed = paired = 0
    a, b = 23, 7
    c, d = a*a+2*b*b, 2*a*b
    for j in (1, 2, 4, 8, 16):
        n = 4*j
        inputs = rng.integers(-100, 101, n).tolist()
        for sign in (-1, 1):
            digits = [a*x+sign*b*y for x, y in zip(inputs, root_action(inputs), strict=True)]
            product = np.convolve(digits, digits).tolist()+[0]
            for k in range(n):
                value = 0
                used = set()
                for left in range(j):
                    right = (k-left) % j
                    if left > right:
                        continue
                    assert left not in used and right not in used
                    used.update((left, right))
                    scale = 1 if left == right else 2
                    fixed += left == right
                    paired += left != right
                    edges = set()
                    for offset, weight in ((0, c), (j, sign*d), (3*j, -sign*d)):
                        for i in range(left, n, j):
                            h = (k-offset-i) % n
                            assert h % j == right
                            edges.add((i, h))
                            flip = -1 if (i+h+offset)//n % 2 else 1
                            value += scale*weight*flip*inputs[i]*inputs[h]
                    assert len(edges) == 12
                assert len(used) == j and value == product[k]-product[k+n]
                checked += 1
    print("Signed coefficient checks, fixed and paired orbits", checked, fixed, paired)


def independent_fits(a, b):
    """a and b are the coefficients of the eighth power of the physical input."""
    credit = 995*Q-1000*N*(2*(a+2*b)+1)
    scale_squared = (a*a+2*b*b)**2+8*a*a*b*b
    return credit > 0 and (1000*WIDTH)**2*scale_squared < credit**2


def radial_limit(a, b, high):
    """Largest integer s with s(a+b sqrt(2)) strictly below high."""
    norm = a*a-2*b*b
    radical = isqrt(2*(high*b)**2)
    if norm > 0:
        return (high*a-radical-1)//norm
    return (radical-high*a)//(-norm)


def guard_limit(u, v, width, fits):
    """Use homogeneity to bracket the final scalar, then check the predecessor cost."""
    d2 = (u*u+2*v*v)**2+8*u*u*v*v
    top = (995*Q)**2//((1000*width)**2*d2)
    for _ in range(5):
        top = isqrt(top)
    if not fits(u*top**8, v*top**8):
        top -= 1
    assert top >= 0 and fits(u*top**8, v*top**8)
    assert not fits(u*(top+1)**8, v*(top+1)**8)
    return top


def paired_fits(a, b):
    return orbit_fits(a, b, PAIRED)


def inventory():
    """Rows x, y, previous spectral, previous integral, independent, coupled."""
    smallest = isqrt(isqrt(grid.H_MIN//4))+1
    largest = (HIGH**2-grid.H_MIN)//(2*HIGH)
    rows = array("I")
    for a in range(1, HIGH//smallest+1):
        b_max = isqrt((HIGH-smallest*a)**2//(2*smallest*smallest))
        delta = 2 if a % 2 == 0 else 1
        for b in range(1, b_max+1):
            norm = abs(a*a-2*b*b)
            lo = max(isqrt(norm//(delta*delta)), isqrt((grid.H_MIN-1)//norm))+1
            if lo > largest or lo > radial_limit(a, b, HIGH) or gcd(a, b) != 1:
                continue
            u, v = grid.eighth(a, b)
            top = guard_limit(u, v, WIDTH, independent_fits)
            if lo > top:
                continue
            assert top <= radial_limit(a, b, HIGH)
            coupled = guard_limit(u, v, PAIRED, paired_fits)
            assert coupled <= top
            spectral = radial_limit(a, b, grid.HIGH)
            if not grid.fits(spectral*a, spectral*b):
                spectral -= 1
            assert grid.fits(spectral*a, spectral*b)
            assert not grid.fits((spectral+1)*a, (spectral+1)*b)
            integral = isqrt(isqrt(isqrt(grid.UPPER//(u+2*v))))
            assert integral <= spectral <= top
            # On odd a retain even s only. The gcd condition makes s unique.
            step = 2 if a % 2 else 1
            start = lo+1 if step == 2 and lo % 2 else lo
            for s in range(start, top+1, step):
                rows.extend((s*a, s*b, s <= spectral, s <= integral, 1, s <= coupled))
    assert rows.itemsize == 4
    return np.frombuffer(rows, dtype=np.uint32).reshape(-1, 6)


def screen(rows):
    """One minus and one plus flag per row through all 36-bit progression primes."""
    live = np.ones((2, len(rows)), dtype=bool)
    keys = grid.sieve_keys(rows, True)
    indices = np.linspace(0, len(rows)-1, 257, dtype=int)
    samples = rows[indices, :2].tolist()
    sample_live = np.ones((2, len(samples)), dtype=bool)
    count = 0
    for q in range(8*grid.M+1, 2**36, 8*grid.M):
        if fmpz(q).is_prime():
            grid.apply_prime(live, keys, q)
            grid.check_samples(q, samples, indices, sample_live, live)
            count += 1
    assert count == 167
    return live


def report(label, mask, live):
    minus, plus = map(int, live[:, mask].sum(axis=1))
    complete = int(np.count_nonzero(mask & live.all(axis=0)))
    stock = (2*int(mask.sum()), minus, plus, minus+plus, complete)
    print(label, "raw, minus, plus, signed, complete pairs", *stock)
    return stock


def prices(jobs, pairs):
    """Reuse the previous equal-height independent log-rate sensitivity."""
    quota = (85*BASE_JOBS+85)//86
    assert quota == 1_522_712
    assert 0 < 2*pairs <= jobs
    hazard = arb(2).log()*86/(85*BASE_JOBS)
    print("Proxy quota, survival required, gross probability if all survive", quota,
          (arb(quota)/jobs).str(10), (1-(-hazard*jobs).exp()).str(12))
    used = min(quota, jobs)
    old = (85*BASE_JOBS-86*used+84)//85
    saved = BASE_JOBS-old-used
    used_pairs = min(used//2, pairs)
    limit = 2-(arb(BASE_JOBS)/100-saved)/used_pairs
    print("New jobs, old jobs, saved, percent, pair cost for 1% saving",
          used, old, saved, (arb(100*saved)/BASE_JOBS).str(10), limit.str(12))


def main():
    ctx.prec = 160
    bounds()
    orbit_test()
    rows = inventory()
    spectral, integral, single, coupled = rows[:, 2:].astype(bool).T
    assert single.all()
    live = screen(rows)
    assert report("Prior spectral", spectral, live) == (1_001_974, 356826, 356171, 712997, 251768)
    assert report("Prior integral", integral, live) == (733650, 261382, 260680, 522062, 184305)
    assert report("Prior coupled", integral & coupled, live)[-1] == 125_683
    single_jobs = report("Independent", single, live)[3]
    paired_rows = report("Coupled", coupled, live)[-1]
    report("Beyond prior spectral", ~spectral, live)
    prices(single_jobs, paired_rows)
    prices(2*paired_rows, paired_rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all guard and census checks")
    main()
