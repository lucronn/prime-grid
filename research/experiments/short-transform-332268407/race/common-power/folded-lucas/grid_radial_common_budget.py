"""Success probability with a single short base and cost of explicit residues."""
from itertools import combinations
from math import comb, gcd, isqrt

from flint import arb, ctx, fmpz

from grid_radial_common_density import BATCHES, N, STEP_BITS
from grid_strip_holdout import small_primes
from proth_interval_budget import mertens

WIDTH = 920_562
BASES = 256
YEAR = 365*86400
BANDWIDTH = 320*10**9
MODULUS_BITS = 150_000_000
PAIR_LIMIT = 160


def short_base():
    """If two bases miss one prime their products give a short nonzero relation."""
    two = arb(2)
    exponent = (N+44-STEP_BITS)//2
    assert 2*exponent == N+44-STEP_BITS
    primes = list(small_primes(65535))[:BASES]
    assert len(primes) == BASES and primes[-1] == 1619
    assert N > 2**28 and 3*STEP_BITS > N+44
    assert 255*(two**(N-STEP_BITS-2))*(1-two**-STEP_BITS)-1 > two**(N-STEP_BITS)
    union = (two**(3*exponent-N+452) * 8 * 32 * 2 / N
             * comb(BASES, 2)*WIDTH*BATCHES)
    success = (arb("0.50285711401")-union)*(BASES-1)/BASES
    assert union < two**-683 and success > arb("0.5008928284")
    print("Largest base, log2 L, two-miss bound, one-base success",
          primes[-1], exponent, union, success)


def collision_controls():
    """For each simultaneous failure find the predicted integer divisible by p."""
    count = 0
    example = None
    for p in small_primes(3000):
        if p < 23:
            continue
        for q in small_primes(isqrt(p)+1):
            if q == 2 or (p-1) % q:
                continue
            h = (p-1)//q
            bad = [b for b in (2, 3, 5, 7, 11, 13, 17, 19) if pow(b, h, p) == 1]
            side = isqrt(h)
            for a, b in combinations(bad, 2):
                residues = {}
                for index in range((side+1)**2):
                    i, j = divmod(index, side+1)
                    val = (a**i*b**j) % p
                    if val in residues:
                        previous_i, previous_j = residues[val]
                        u, v = i-previous_i, j-previous_j
                        diff = a**max(u, 0)*b**max(v, 0)-a**max(-u, 0)*b**max(-v, 0)
                        assert diff != 0 and abs(diff).bit_length() <= 32*side and diff % p == 0
                        example = p, q, a, b, u, v
                        count += 1
                        break
                    residues[val] = i, j
                else:
                    raise AssertionError("Predicted collision missing")
    assert count > 0
    print("Scaled simultaneous failures with relations", count, "last", example)


def capacity(depth):
    """Charge one write per dense chain step, allowing the first 64 steps for free."""
    available = BANDWIDTH*YEAR*8//(depth-64)
    labels = 0
    while (labels+1)*N-PAIR_LIMIT*comb(labels+1, 2) <= available:
        labels += 1
    return labels


def selection():
    two = arb(2)
    assert WIDTH*BATCHES < 2**26
    assert (WIDTH*BATCHES)**2 < 2**52
    height = two**(N+44)
    span = two**(N-STEP_BITS-2)
    large_gcd = (two**-PAIR_LIMIT+2*(1+height.log())/span+height/span**2)
    large_gcd *= comb(WIDTH*BATCHES, 2)/(1-two**-1000)**2
    assert large_gcd < two**-108
    trial_bits = fmpz.primorial_ui(100_000_000).bit_length()
    assert trial_bits == 144_251_803 < MODULUS_BITS
    gap = N-STEP_BITS-2-MODULUS_BITS-1
    assert gap == 71_461_055
    assert 35+2+STEP_BITS+MODULUS_BITS < N
    v = mertens(2**28, 1)*(arb(N)/(28*(2**28-1))).exp()
    rho = 2*v/(gap*two.log())/(1-two**-500)
    assert rho < arb("0.000001459571")
    minimum = (arb("0.5")-large_gcd)/rho
    assert 342566 < minimum < 342567
    print("Primorial bits, hidden length exponent, V, single probability, minimum", trial_bits,
          gap, v, rho, minimum)
    for depth, slots, hints in ((N, 731, 8), (STEP_BITS, 2195, 7)):
        assert capacity(depth) == slots
        bound = large_gcd+slots*rho
        augmented = large_gcd+slots*rho*2**hints
        assert augmented < arb("0.5")
        print("Depth, slots, upper probability, extra bits, augmented bound", depth, slots,
              bound, hints, augmented)
    bits = WIDTH*N
    print("Unsieved product TB, one batch dense written years", bits/(8*10**12),
          bits*(N-64)/(8*BANDWIDTH*YEAR))


def pair_control():
    """Check the common-divisor bound by enumerating two independent intervals."""
    q, a, b, starts, limit = 101, 6, 14, range(10, 120), 40
    left = [1+2*q*a*k for k in starts]
    right = [1+2*q*b*k for k in starts]
    actual = sum(gcd(m, n) > limit for m in left for n in right)
    # Enumerate all shared divisors by incidences, independently of gcd.
    support = {}
    for m in left:
        for d in range(1, isqrt(m)+1):
            if m % d == 0:
                for shared in {d, m//d}:
                    if shared > limit:
                        support[shared] = support.get(shared, 0)+1
    events = 0
    for d, count in support.items():
        other = sum(n % d == 0 for n in right)
        assert max(count, other) <= len(starts)//d+1
        events += count*other
    assert 0 < actual <= events
    print("Small interval pairs, large gcds and divisor events", len(starts)**2, actual, events)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    short_base()
    collision_controls()
    pair_control()
    selection()
