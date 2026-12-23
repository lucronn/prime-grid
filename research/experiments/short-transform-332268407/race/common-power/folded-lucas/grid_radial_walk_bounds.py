"""Probability and size checks for the short rational walk through the 62 rows."""
from math import gcd, lcm

from flint import acb, arb, ctx, fmpz

from grid_radial_common_budget import WIDTH
from grid_radial_common_density import BATCHES, N
from grid_radial_multinomial_oscillation import SCREEN, UPPER, finite_sums
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import (
    batch_moments, discrepancy, locate, step_distribution, truncation_loss,
)


PRIME_BITS = 64
HALF_BITS = 94_026
MIN_BITS = N - UPPER + 6 - HALF_BITS
MAX_BITS = 222_000_000


def sizes():
    """D=P/2, R'=DM, V the product of the 61 fresh prime denominators."""
    assert SCREEN == 65_536 and (fmpz.primorial_ui(SCREEN)//2).bit_length() == HALF_BITS
    assert BATCHES == 62 and LEAVES*BITS == UPPER
    # 255X/(2q) - qP > 64X/q, and 255 ceil(X/(2q)) < 256X/q.
    assert 2*UPPER + HALF_BITS + 1 < N and 255 - 2 > 128
    assert MIN_BITS == 221_149_926
    upper = N - (BITS - 1)*LEAVES + 8 - (HALF_BITS - 1)
    assert upper < MAX_BITS
    vbits = (BATCHES - 1)*PRIME_BITS
    # rho_i = sum_{j<=i} t_j V/v_j < 61V. Then 0<=d_i=Vc_i+D rho_i<62DV.
    # max h_i - min h_i < V + 61V/M < V+1. Shift by min h_i to avoid inverses.
    small = HALF_BITS + vbits + BATCHES.bit_length()
    assert vbits == 3904 and small == 97_936 and small < MIN_BITS
    assert N - UPPER - 1 > small  # even K is larger than every d_i
    stored = upper + BATCHES*HALF_BITS + 2*vbits
    print("Bounds on log2 M, V and d_i bit limits, stored walk bits",
          MIN_BITS, upper, vbits, small, stored)


def spectrum():
    """Average the geometric sum separately at every signed wrap count."""
    two = arb(2)
    # Modulus-120 prime count on [2^63,2^64), then reject divisors of M.
    low = (PRIME_BITS - 1)*two.log()
    assert low > arb(8*10**9).log() and 1 - 96/(840*low) > arb("0.99")
    raw = arb("0.99")*two**(PRIME_BITS - 1)/(PRIME_BITS*two.log())
    rejected = arb(MAX_BITS)/(PRIME_BITS - 1)
    pool = raw - rejected
    # For fixed signed 0<|h|<=M/2 the equality vj=h+lM gives |l|<=2^63.
    # Each nonzero h+lM has at most (MAX_BITS+64)/63 eligible prime divisors.
    per_wrap = arb(MAX_BITS + PRIME_BITS)/((PRIME_BITS - 1)*pool)
    # 1 + 2 sum_{l=1}^L 1/(2l-1) <= 3 + log(2L-1).
    bound = per_wrap*(3 + PRIME_BITS*two.log())
    assert rejected/raw < arb("1.72e-11") and bound < arb("8.109e-10") < two**-30
    print("Prime choices lower bound, rejection and per-wrap upper bounds",
          pool, rejected/raw, per_wrap)
    print("Nonconstant spectral norm upper bound", bound)
    return bound


def group_error():
    """One common independent base. This bound allows arbitrary fixed screen rows."""
    two = arb(2)
    positions = BATCHES*WIDTH
    assert PRIME_BITS < BITS and HEIGHT % 2 == 0
    # The shorter divisor of an exceptional composite is 1 mod r, <= sqrt(H).
    # In a screened row each possible divisor hits at most 1/d + 1/M of k.
    inverse_r = two**(1 - BITS)
    composite = inverse_r*(1 + (HEIGHT//2)*two.log() + two**(HEIGHT//2 - MIN_BITS))
    # Uniform on [0,H) assigns each residue mod p<H mass <=2/p, including zero.
    # V is odd and coprime to q, so powering by V preserves both sign tests.
    long = 2*inverse_r + 2*two**(-N)
    # Alternatively use [1,2^(N-UPPER)] and complete each nonprincipal character.
    short = inverse_r + (1 + HEIGHT*two.log())*two**(HEIGHT//2 - N + UPPER)
    assert short < long
    total = positions*(composite + LEAVES*long)
    assert total < two**-458
    print("Composite, full-width base, shorter base, combined detector risk",
          positions*composite, positions*LEAVES*long, positions*LEAVES*short, total)
    return two**-450


def fixed_rows(rate):
    """Compare with independent completions for the same fixed q and residues."""
    # Projecting onto missed sets gives no-hit <= product(1-(1-rate)*p_i).
    # This is independent sampling with each hit independently erased. Given
    # any hits, losing them all costs <=rate. Telescoping also bounds the
    # absolute change by (rows-1)*rate/4, from variances of [0,1] functions.
    absolute = (BATCHES - 1)*rate/4
    assert 1 - rate > arb("0.999999999189") and absolute < arb("1.237e-8")
    print("Fixed-row retained hit fraction, two-sided change before abort",
          1 - rate, absolute)
    # To compare with independent unit-conditioned completions, use the
    # smaller missed sets "unit and no hit". After thinning, subtract the
    # chance of any nonunit once, including any detector error separately.
    abort = BATCHES*LEAVES*arb(2)**(1 - BITS)
    print("Unit-conditioned retained fraction and subtractive risk", 1 - rate, abort)
    return abort


def full_experiment(rate, nonunits, detector_loss):
    """Use the joint Z,c chain with refreshed uniform c and stationary start."""
    two = arb(2)
    alpha = arb("0.85")
    abort = step_distribution(alpha) + discrepancy(alpha)
    hit, pairs = batch_moments(*finite_sums())
    trim = truncation_loss()
    # In the original interval nonunits cost <2^-492 per row. Removing the
    # tail loses at most trim. On the shortened interval q divides M exactly.
    p = hit*(1 - two**-492) - trim
    assert p > arb("0.01120327") and nonunits < two**-487
    no_hit = (1 - p)*(1 - (1 - rate)*p)**(BATCHES - 1)
    existence = (1 - abort)*(1 - no_hit) - nonunits
    assert existence > arb("0.5026807781")
    assert existence - detector_loss > arb("0.5026807781")
    print("Unit hit per row, nonunit abort upper bound", p, nonunits)
    print("Prime present and no abort, group detector success lower bounds",
          existence, existence - detector_loss)
    # Y counts prime labels, zeroed on nonunits. batch_moments certifies the
    # mean and second factorial moment bounds before trimming. At distance d
    # the covariance is at most rate^d Var(Y), even for a nonsymmetric walk.
    second = (arb("0.046784") + arb("0.005772"))/(1 - trim)
    correction = 2*(BATCHES - 1)*rate*second/(1 - rate)
    walked = pairs/(1 - trim)**2 + correction
    assert correction < arb("5.2e-9") and walked < arb("8.635615")
    assert 255*(1 - trim) > 2  # each k still has mass <=q/X for the entropy bound
    print("Lag correction and full ordered pair upper bound", correction, walked)
    locate(alpha, existence, walked)


def toy_walk(modulus):
    """Exact transition counts, Fourier eigenvalues and no-hit checks."""
    q = 7
    choices = [5, 7, 11, 13]
    pool = [v for v in choices if gcd(v, modulus) == 1]
    assert modulus % (2*q) == 0 and q not in pool
    unit = lcm(*pool)
    counts = [0]*modulus
    for v in pool:
        for t in range(v):
            counts[t*pow(v, -1, modulus) % modulus] += unit//v
    total = sum(counts)
    assert total == len(pool)*unit
    root = acb(0, 2*arb.pi()/modulus).exp()
    rate = arb("0.51")
    for h in range(1, modulus//2 + 1):
        direct = sum(count*root**(h*i) for i, count in enumerate(counts))/total
        geometric = acb(0)
        for v in pool:
            j = h*pow(v, -1, modulus) % modulus
            if 2*j > modulus:
                j -= modulus
            wrap, rem = divmod(v*j - h, modulus)
            assert rem == 0 and 2*abs(wrap) <= v + 1
            term = (1 - root**h)/(v*(1 - root**j))
            if wrap:
                assert abs(term)*(2*abs(wrap) - 1) < 1
            geometric += term
        assert (direct - geometric/len(pool)).contains(0) and abs(direct) < rate

    def avoid(masks, weight):
        values = [1]*modulus
        for mask in reversed(masks):
            values = [flag*sum(count*values[(z + d) % modulus]
                               for d, count in enumerate(counts))
                      for z, flag in enumerate(mask)]
        return arb(sum(values))/(modulus*(weight*total)**len(masks))

    # D=3, P=6. A fresh c in {0,1,2} restores a uniform k each round.
    rows = [0, 2, 1, 0]
    misses, units = [], []
    for c in range(3):
        ks = [1000 + c + 3*z for z in range(modulus)]
        units.append([int(k % q != 0) for k in ks])
        misses.append([int(not (k % q and fmpz(1 + 2*q*k).is_prime())) for k in ks])
        assert sum(units[-1])*q == (q - 1)*modulus
    rejected = 1 - avoid([units[c] for c in rows], 1)
    assert 0 < rejected < arb(len(rows))/q
    average = [sum(column) for column in zip(*misses, strict=True)]
    p = 1 - arb(sum(average))/(3*modulus)
    stationary = avoid([average]*len(rows), 3)
    assert stationary < (1 - p)*(1 - (1 - rate)*p)**(len(rows) - 1)
    fixed = [misses[c] for c in rows]
    independent = arb(1)
    for mask in fixed:
        independent *= arb(sum(mask))/modulus
    actual = avoid(fixed, 1)
    assert 1 - actual > (1 - rate)*(1 - independent)
    assert abs(actual - independent) < (len(rows) - 1)*rate/4
    conditioned = arb(1)
    unit_misses = []
    for c in rows:
        row = [a*b for a, b in zip(misses[c], units[c], strict=True)]
        unit_misses.append(row)
        conditioned *= arb(sum(row))/sum(units[c])
    assert 1 - avoid(unit_misses, 1) > (1 - rate)*(1 - conditioned)
    print("Toy modulus, rejected denominators, nonunit abort, walks missing all",
          modulus, len(choices) - len(pool), rejected, stationary, actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    for size in (14, 28, 56, 70):
        toy_walk(size)
    sizes()
    bound = spectrum()
    nonunits = fixed_rows(bound)
    full_experiment(bound, nonunits, group_error())
