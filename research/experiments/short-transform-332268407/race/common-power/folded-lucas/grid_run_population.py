"""Count eligible theta labels, verify raw zeros, and bound the nine-layer model."""
from math import comb, factorial, isqrt
from time import process_time

from flint import arb, ctx
import numpy as np

from grid_divisor_runs import CAP, layer, read_table
from grid_proth_windows import exclusions
from grid_run_late import new_hits
from grid_run_theta import LAYERS, K
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree
from proth_binary_interval import COUNT, LIMIT, offset
from proth_cm58wraplogarchive import prime_index
from proth_interval_budget import TEST, YEAR, eta, mertens
from proth_interval_nodes import interval


def eligible():
    """All a = p b^2 with v_p(b) even, p = 5 mod 12, and gcd(b,6) = 1."""
    q = prime_index(4, LIMIT+1, list(small_primes(isqrt(LIMIT)))[1:])
    primes = q[q % 12 == 5]
    mask = np.zeros(COUNT, dtype=bool)
    total = 0
    for b in range(1, isqrt(LIMIT//5)+1, 2):
        if b % 3 == 0:
            continue
        p = primes[:primes.searchsorted(LIMIT//(b*b), "right")]
        use = np.ones(len(p), dtype=bool)
        for i, prime in enumerate(p[:p.searchsorted(b, "right")]):
            v = b
            while v % prime == 0:
                use[i] = not use[i]
                v //= prime
        labels = p[use]*(b*b)//6
        mask[labels] = True
        total += len(labels)
    assert total == int(mask.sum()) == 859501 and not mask[1::2].any()
    assert 12*(K-1)+5 == LIMIT-6
    print("Offsets, prime offsets, eligible", K, len(primes), total)
    return mask


def prove_zeros(y, rows):
    """One odd-valuation divisor q with n/q nonsquare suffices at each label."""
    t, j, q = np.vstack(rows).T
    p, inverse = np.unique(q, return_inverse=True)
    squares = p*p
    # Direct reduction of the full integer, independent of the projection scan.
    r = remainder_tree(squares, y)[inverse]
    assert int(p.max())**2*4 < 2**63
    for i in LAYERS:
        take = t >= i
        r[take] = 4*r[take] % (q[take]*q[take])
    r += offset(j)
    assert (r % q == 0).all() and (r % (q*q) != 0).all()
    # n/q square would imply q = 17 mod 24 and q square at each small prime.
    suspects = p[p % 24 == 17]
    for s in small_primes(503):
        if s <= 3:
            continue
        qr = np.zeros(s, dtype=bool)
        qr[np.arange(s)**2 % s] = True
        suspects = suspects[qr[suspects % s]]
        if len(suspects) == 0:
            break
    assert len(suspects) == 0
    total = len(np.unique(COUNT*t+j))
    print("Witnesses, primes, last local check, distinct proven zeros",
          len(q), len(p), s, total)
    return total


def population(y):
    mask = eligible()
    q, residues = read_table()
    key, primes = exclusions().astype(np.int64).T
    extra = new_hits(y)
    rows = []
    sizes = []
    for t in LAYERS:
        i, j = layer(q, residues, t)
        use = key//COUNT == t
        k, _, new = next(extra)
        assert t == k
        late = np.asarray(new, np.int64).reshape(-1, 2)
        labels = np.concatenate((j, key[use] % COUNT, late[:, 0]))
        factors = np.concatenate((q[i], primes[use], late[:, 1]))
        keep = mask[labels]
        labels = labels[keep]
        rows.append(np.column_stack((np.full(len(labels), t), labels, factors[keep])))
        sizes.append(int(mask.sum())-len(np.unique(labels)))
    print("Eligible unresolved per layer", sizes)
    verified = prove_zeros(y, rows)
    assert int(mask.sum())*len(LAYERS) == sum(sizes) + verified
    assert sum(sizes) == 7608485 and verified == 127024
    return sum(sizes)


def model(count):
    """Conditional model with shared quadratic residues and independent thinning."""
    ctx.prec = 144
    z = CAP
    rate = arb("1.20e-7")
    correction = arb(2*2400)/(z-3) + arb(2*403216)/(2**30-3)
    low = rate*mertens(z, -1)/arb("31.5863")*(-eta(z)).exp()
    high = rate*mertens(z, 1)/arb("31.5859")*(eta(z)+arb(1)/(LIMIT-2)+correction).exp()
    print("Positions, conditional rates", count, float(low), float(high))
    assert 4**(len(LAYERS)-1)*LIMIT < z*z
    # For at most 13 simultaneous tests the relative error is bounded by J_r.
    # Each pair collides at at most one unqueried prime. Truncate the alternating
    # sum for exactly j hits after 11 extra terms for a lower bound.
    def relative_error(r):
        pairs = comb(r, 2)
        loss = arb(8*pairs)/(z-1)
        gain = (arb(2*pairs)/(z-2)).exp()-1
        assert gain <= loss
        return loss
    error = arb(0)
    for j in (1, 2):
        error += (count*high)**(j+12)/(factorial(j)*factorial(12))
        for k in range(12):
            error += (count*high)**(j+k)*relative_error(j+k)/(factorial(j)*factorial(k))
    # Bound the independent comparison directly using all probabilities in [low,high].
    odds = low/(1-low)
    independent = (1-high)**count*(count*odds + comb(count, 2)*odds**2)
    # Rosser-Schoenfeld pi(x) < 1.256 x/log x and partial summation past z.
    pi_z = 3019815+937994
    risk = arb(2*count)/(z-1)*(arb("2.512")/arb(z).log() - arb(pi_z)/z)
    lower = independent-error-risk
    print("Independent lower, joint error, square loss, modeled lower",
          *(float(x) for x in (independent, error, risk, lower)))
    print("One-year seconds available for both moments", YEAR-1000-564000-2*TEST)
    assert lower > arb("0.5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    model(population(interval()[1]))
    print("CPU s", round(process_time()-start, 3))
