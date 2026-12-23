"""Interval checks for the 573-seed step and the complete 62-batch search."""
from math import comb

from flint import arb, ctx, fmpz

from grid_radial_common_budget import WIDTH
from grid_radial_common_density import BATCHES, CAP, N
from grid_radial_crowd import LAST, SEED
from grid_radial_multinomial import INDEX_BITS, PRECISION
from grid_radial_multinomial_bounds import coverage
from grid_radial_multinomial_oscillation import SCREEN, UPPER, finite_sums
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed import LEVELS, LOW, progressions
from grid_strip_holdout import small_primes


LENGTH_BITS = N - UPPER - 1  # R = 255 ceil(X/(2q)) > 255 * 2^LENGTH_BITS


def step_distribution(alpha):
    """Bound each point mass before the abort on duplicate final factors."""
    two = arb(2)
    roots = [p for p in small_primes(1023) if p >= 813 and SEED % (p - 1) == 0]
    seeds = [p for _, _, row in progressions(roots, LOW, LAST)
             for p in row if fmpz(p).is_prime()]
    assert len(roots) == 9 and len(seeds) == len(set(seeds)) == 573
    assert LOW == 2**28 and LAST < 2**29
    assert LEVELS == ((60, 256), (176, 1024), (512, 2048))
    child_bits = 29
    mass = arb(1)/len(seeds)
    for bits, cap in LEVELS:
        # At most two child primes divide p-1, and at most cap starting
        # offsets can reach the specified k, even at a truncated right end.
        assert 3*(child_bits - 1) >= bits
        length = 2**(bits - child_bits - 2) - 1
        # The modulus-120 theta estimate gives the fallback prime pool size.
        log_low = (bits - 1)*two.log()
        assert log_low > arb(8*10**9).log()
        assert 1 - 96/(840*log_low) > arb("0.99")
        pool = arb("0.99")*two**(bits - 1)/(bits*two.log())
        assert 1/pool < 2*bits*two**(-bits)
        mass = 2*cap*mass/length + 2*bits*two**(-bits)
        print("Factor bits and log2 point mass upper bound", bits, mass.log()/two.log())
        child_bits = bits
    assert child_bits == BITS and LEAVES == 216_697 and UPPER == BITS*LEAVES
    assert HEIGHT == N + 44 and 3*(BITS - 1)*LEAVES > HEIGHT
    assert 100*UPPER < 35*N
    # For j distinct prime divisors sum over the injective placements into
    # independent chains. Abort mass is excluded from every such event.
    inclusion = LEAVES*mass
    duplicate = comb(LEAVES, 2)*mass
    assert inclusion < two**(-alpha*BITS) and duplicate < two**-419
    print("Log2 inclusion per factor, duplicate risk", inclusion.log()/two.log(), duplicate)
    return duplicate


def discrepancy(alpha):
    """Vaughan's cutoff H^u and the maximal bound over all dyadic conductors."""
    two = arb(2)
    u = arb("0.11")
    top = arb("0.35")*HEIGHT
    assert top < 2**27 and 2 + (HEIGHT + 2)*two.log() < 2**28
    assert 2*CAP == 2**36 and 2*CAP <= 120*2**30
    # Relative log2 contributions after multiplying by D^-alpha. Only
    # D^-alpha itself is largest at the bottom of the conductor range.
    exponents = ((3 - alpha)*top + (2*u - 1)*HEIGHT,
                 -alpha*(BITS - 1),
                 (1 - alpha)*top - u*HEIGHT/2,
                 (2 - alpha)*top - HEIGHT/2)
    twist = two**(36 + 30 + 12 + 27 + 6*28)
    correction = two**(36 + 28 + top - HEIGHT)
    average = twist*sum(two**power for power in exponents) + correction
    loss = WIDTH*average*two**100
    assert average < two**-159 and loss < two**-39
    print("Log2 maximal terms", *exponents)
    print("Mean discrepancy, probability any scale exceeds 2^-100", average, loss)
    return loss


def batch_moments(single, pairs, total):
    """Prime moments on the full k interval conditioned on gcd(k,q)=1."""
    two = arb(2)
    log_two = two.log()
    w = (N - 1)*log_two
    v = HEIGHT*log_two
    assert N*log_two > 100_000_000*arb(10).log() and v < 100_000_014*arb(10).log()
    assert w > max(arb(8*10**9).log(), arb("0.03")*two**18*(36*log_two)**3)
    assert 2*two**(44 - 100)/255 < two**-60
    assert arb(257)/255*CAP/(160*w) + two**-60 < 1
    assert LEAVES*(two**(1 - BITS) + two**(-LENGTH_BITS)) < two**-492
    assert 2*LEAVES/(two**(BITS - 1) - 1) < two**-492
    retained = 1 - two**-492
    ratio = 1 + two**-492  # q/phi(q)
    lower = ((single - 2)*(1 - two**-60) - arb(257)/255*2*(total - 1)/(160*w))/v
    lower -= WIDTH*two**-492
    upper = 2*single*ratio/(LENGTH_BITS*log_two*retained)
    log_z = arb("0.499")*LENGTH_BITS*log_two
    rounding = WIDTH**2*(1 + v)**2*two**(-arb("0.002")*LENGTH_BITS)
    assert rounding < two**-400_000
    # Sieve primes dividing q must be excluded from both harmonic variables.
    same = (2*pairs*ratio**2/log_z**2 + rounding)/retained
    hit = lower - same/2
    all_pairs = BATCHES*same + BATCHES*(BATCHES - 1)*upper**2
    assert lower > arb("0.0140892591") and upper < arb("0.046784")
    assert same < arb("0.005772") and hit > arb("0.0112032")
    assert all_pairs < arb("8.636")
    print("Scale sum, pair coefficient, unweighted scale sum", single, pairs, total)
    print("One-batch mean lower and upper bounds", lower, upper)
    print("One-batch ordered pairs, hit, all ordered pairs", same, hit, all_pairs)
    return hit, all_pairs


def truncation_loss():
    """Trim fewer than q times the screen primorial entries before taking units."""
    two = arb(2)
    assert SCREEN == 65_536  # finite_sums checks the 94,027-bit primorial
    loss = BATCHES*two**(UPPER + 94_027 - LENGTH_BITS)/(255*(1 - two**-492))
    assert loss < two**-100_000_000
    print("Log2 joint truncation risk", loss.log()/two.log())
    return two**-100_000_000


def locate(alpha, existence, all_pairs):
    """Charge the losses for the global 64-bit read, 26 splits and order proof."""
    two = arb(2)
    assert WIDTH*BATCHES < 2**INDEX_BITS and INDEX_BITS == 26 and PRECISION == 64
    assert 255*(1 - two**-492) > 2  # each k has probability at most q/X
    possible = HEIGHT//(BITS - 1)
    assert possible == 650_083
    tenth = arb("0.1")
    entropy = -(tenth*tenth.log() + (1 - tenth)*(1 - tenth).log())/two.log()
    exception = 1 + 2*HEIGHT*entropy + INDEX_BITS + possible - N + (1 - alpha)*UPPER
    assert exception < -3_306_400
    bias = (1 - tenth*(1 - 1/two.sqrt()))**1024
    phase = two**-16 + 2*(1 - two**-16)*(two**-29 + bias)
    assert (2**29 - 1)*(two**-31 + two**-62) < arb("0.25")
    assert 2**(PRECISION - 32 - INDEX_BITS) > 2*(INDEX_BITS + 1)
    mask = coverage()
    isolation = all_pairs/128**2
    witness = LEAVES*two**(1 - BITS)
    assert witness < two**-493
    success = existence - two**exception - phase - mask - isolation - witness
    assert success > arb("0.50213842")
    print("Log2 low-transition exception, character bias", exception, bias)
    print("Phase, isolation and one random witness losses", phase, isolation, witness)
    print("Certified success lower bound with 27 accurate reads", success)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    alpha = arb("0.85")
    duplicate = step_distribution(alpha)
    bad_step = discrepancy(alpha)
    hit, all_pairs = batch_moments(*finite_sums())
    assert BATCHES == 62
    existence = (1 - duplicate - bad_step)*(1 - (1 - hit)**BATCHES) - truncation_loss()
    assert existence > arb("0.50268077")
    print("Prime existence lower bound across 62 batches", existence)
    locate(alpha, existence, all_pairs)
