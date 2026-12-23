"""A mixed 2,3-power cyclotomic candidate and a conditional single-index ceiling.

Use X=B^L and N=X²−X+1=Φ_(6L)(B). The small certificates use gfn_phi6.py.
The gross probability comparison follows gfn_discovery_homogeneous.md. It
transfers a prime-density model and a wheel-position budget, without charging
for different arithmetic, screening, retries, proof or independent replay.
"""

from math import prod

from flint import arb, ctx, fmpz

from gfn_cyclotomic_wheel import FERMAT, count
from gfn_phi6 import label
from structure import primes_through, strong_prime_check


L = 3 * (1 << 21)
DEGREE = 2*L
ORDER = 6*L
LOW, HIGH = 88_569_847, 96_768_929
HEIGHT = 333_800_000
REFERENCE_HEIGHT = 333_192_839
REFERENCE_JOBS = 1_591_069
REFERENCE_CUT = 322_930_246_719 << 44  # gfn_discovery_prefix42.md
FOURTH_CUT = 13 << 80


def log2(x):
    return arb(x).log()/arb(2).log()


def residues(length):
    """For either parity, (11/N)=(N/11) since X is zero or one modulo four."""
    assert length % 2 == 0
    for b in range(4):
        x = pow(b, length, 4)
        assert x == b % 2 and (x*x-x+1) % 4 == 1
    allowed = []
    for b in range(11):
        x = pow(b, length, 11)
        if pow(x*x-x+1, 5, 11) == 10:
            allowed.append(b)
    assert allowed == list(range(2, 10))
    return allowed


def inventory(min_bits):
    # B^D (1−1/B) < N < B^D. Check both neighbors of each endpoint
    # before restricting the residue. N increases strictly for B >= 2.
    def lower(b):
        return DEGREE*log2(b)+log2(1-arb(1)/b)

    assert DEGREE*log2(LOW-1) < min_bits < lower(LOW)
    assert DEGREE*log2(HIGH) < HEIGHT < lower(HIGH+1)
    allowed = residues(L)
    sizes = []
    for parity in (0, 1):
        size = sum((HIGH-r)//22-(LOW-1-r)//22
                   for r in range(parity, 22, 2) if r % 11 in allowed)
        sizes.append(size)
    assert sizes == [2_981_484, 2_981_486]
    assert sum(sizes) == sum((HIGH-r)//11-(LOW-1-r)//11 for r in allowed)
    print("Degree, order, inclusive B, raw even and odd counts", DEGREE, ORDER, LOW, HIGH, *sizes)
    print("Endpoint bit slack", float(lower(LOW)-min_bits), float(HEIGHT-DEGREE*log2(HIGH)))
    return sum(sizes)


def small_checks():
    """For q | N, q=2,3 are impossible as L is even. Then X³=−1 and
    X != −1 mod q, so ord_q(X)=6. If t=ord_q(B), t/gcd(t,L)=6 forces
    t=6L since L uses only 2 and 3. Conversely ord_q(B)=6L gives a root.
    The cyclic field group therefore gives exactly φ(6L)=2L roots for
    q=1 mod 6L and none elsewhere. This also identifies the polynomial.
    """
    assert ORDER == (1 << 22)*9 and ORDER//2-ORDER//6 == DEGREE
    for length in (6, 12, 18):
        order = 6*length
        for q in primes_through(257):
            hits = 0
            for b in range(q):
                x = pow(b, length, q)
                root = (x*x-x+1) % q == 0
                exact = (pow(b, order, q) == 1 and pow(b, order//2, q) != 1
                         and pow(b, order//3, q) != 1)
                assert root == exact
                hits += root
            assert hits == (2*length if (q-1) % order == 0 else 0)

        allowed = residues(length)
        tested = proved = 0
        for b in range(2, 65):
            if b % 11 not in allowed:
                continue
            x = b**length
            n = x*x-x+1
            assert n % 4 == 1 and pow(n, 5, 11) == 10
            # X | N−1 and X > sqrt(N). Use every prime of B for
            # Pocklington, including two precisely when B is even.
            assert (n-1) % x == 0 and x*x > n
            certified = label(n, b, x, phi=True)
            sign = pow(11, (n-1)//2, n) == n-1
            assert certified == bool(fmpz(n).is_prime())
            # Equality here is a finite control. A sign pass still needs proof.
            assert sign == certified
            proved += certified
            tested += 1
        assert tested == 48 and proved == {6: 10, 12: 4, 18: 3}[length]
        print("Small L, certificates, failed signs", length, proved, tested-proved)


def complete_period():
    """Each q is coprime to 22. CRT preserves all roots in each allowed class.
    This product describes complete periods, not the finite interval of bases.
    """
    primes = []
    for q in range(ORDER+1, 1 << 40, ORDER):
        prime = bool(fmpz(q).is_prime())
        assert strong_prime_check(q) == prime
        if prime:
            primes.append(q)
    survival = prod(1-arb(DEGREE)/q for q in primes)
    assert len(primes) == 3312 and primes[0] == 113_246_209 > HIGH
    assert arb(".61356658") < survival < arb(".61356659")
    print("40-bit prime positions and complete-period survival", len(primes), survival.str(15))
    return survival


def gross_odds(raw, survival, rate):
    # The spacing increases ninefold. The old wheel kept only 2/3 of
    # positions at three, and the new progression keeps them all.
    # Correct the five extra positions from rounding the last wheel turn.
    nominal = 6*REFERENCE_CUT
    old = count(1 << 22, REFERENCE_CUT, FERMAT)
    assert count(ORDER, nominal, FERMAT[1:]) == old+5
    cut = next(nominal-j*ORDER for j in range(1, 65)
               if count(ORDER, nominal-j*ORDER, FERMAT[1:]) == old)
    assert cut == nominal-6*ORDER
    depth = log2(cut)
    p0 = rate*log2(REFERENCE_CUT)/REFERENCE_HEIGHT
    p4 = rate*log2(FOURTH_CUT)/REFERENCE_HEIGHT
    p = rate*depth/HEIGHT
    miss = (1-p0)**REFERENCE_JOBS
    jobs = int((miss.log()/(1-p).log()).ceil().unique_fmpz())
    assert jobs == 1_545_390 and (1-p)**jobs <= miss < (1-p)**(jobs-1)
    step_saving = 1-arb(jobs*HEIGHT)/(REFERENCE_JOBS*332_192_429)
    print("Matched wheel count, cutoff and assumed depth", old, cut, depth.str(14))
    delivery = arb(".500088989126348")  # Earlier grid only, gfn_discovery_prefix42.md
    assert delivery < 1-miss
    print("Reference delivery, gross probability, matching gross jobs",
          float(delivery), (1-miss).str(14), jobs)
    print("Modeled yield gain vs current and fourth-power depth proxies, %", float(100*(p/p0-1)),
          float(100*(p/p4-1)))
    print("Binary step sensitivity, % saved", float(100*step_saving))
    retention = survival*40/depth
    needed = int((jobs/retention).ceil().unique_fmpz())
    assert needed == 5_340_739
    print("Raw supply, required fraction, modeled survivors and modeled raw count",
          raw, float(arb(jobs)/raw), float(raw*retention), needed)


def ceiling(min_bits, rate):
    """One fixed index m>2, integer B>=2 and D=φ(m). Charge each test the
    maximum bit length H<=340,000,000 and assume depth log₂(Q0 D/2²¹).
    This depth law need not equal the cutoff at fixed wheel positions for
    arbitrary m. Compare only modeled p per test in pools reaching 50% gross.
    """
    # gfn_discovery_family_gap.md gives 3^(D/2) <= 2^340000000.
    assert 3**43 > 2**68
    minimum = 1_400_000
    d0 = log2(REFERENCE_CUT)
    d4 = log2(FOURTH_CUT)
    best_rate = rate*(d0+log2(430_000_000)-21)/min_bits
    gross = 1-(1-best_rate)**minimum
    assert gross < arb(".491")

    # For every primitive root ζ, B−1 <= |B−ζ| <= B+1. Therefore
    # B_min >= 2^(h/D)−1 and B_max >= B_min+minimum−1.
    # H >= F(D)=D log₂(2^(h/D)+minimum−3). F is convex as the
    # perspective of log-sum-exp. G below is consequently concave.
    def gap(degree):
        x = (min_bits*arb(2).log()/degree).exp()
        width = x+minimum-3
        f = degree*log2(width)
        derivative = (f-min_bits*x/width)/degree
        depth = d0+log2(degree)-21
        penalty = arb("1.0156")*d4
        g = REFERENCE_HEIGHT*depth-penalty*f
        slope = REFERENCE_HEIGHT/(degree*arb(2).log())-penalty*derivative
        return g, slope

    left, right = 12_600_000, 12_610_000
    g, slope = gap(left)
    _, end_slope = gap(right)
    assert slope > 0 > end_slope
    # The global maximum lies here, beneath the tangent at the left.
    tangent = g+(right-left)*slope
    assert tangent < 0
    print("Gross cap at 1.4M tests, slopes, tangent ceiling",
          gross.str(13), slope.str(12), end_slope.str(12), tangent.str(12))
    print("Single-index yield ratio to fourth-power proxy below 1.0156 under degree law")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with ctx.workprec(192):
        floor_bits = 99_999_999*log2(10)
        density = arb("1.781072417990198")
        population = inventory(floor_bits)
        small_checks()
        gross_odds(population, complete_period(), density)
        ceiling(floor_bits, density)
