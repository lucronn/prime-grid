"""Check the reciprocal grid with a 150-million wheel and sieve the shift c."""
from fractions import Fraction
from math import comb, gcd, lcm, prod

from flint import arb, ctx, fmpz

from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_reciprocal_proth import B, N


Y = 150_000_000
T = 5_000
ANY_ROWS = 959
ROWS = 1_128
COUNT = ROWS*T
UPPER = LEAVES*BITS
LOWER = LEAVES*(BITS-1)
W_LOWER = 216_380_000
W_BITS = 216_442_000
K_BITS = 4_800_000
K_UPPER = 5_100_000
Z_BITS = 108_000_000


def wheel_bounds():
    """Dusart 5.2 and 6.12, using natural logs except for bit sizes."""
    two = arb(2)
    assert T < B == 2**23 and B < Y < 2**(BITS-1)
    assert Y >= 122_568_683 and Y >= 2_973
    log_y = arb(Y).log()
    bits = lcm(*range(1, T+1)).bit_length()
    assert bits == 7_211
    error = arb("0.05")/log_y**2
    lo = Y*(1-error)/two.log() + bits - 1
    hi = Y*(1+error)/two.log() + bits
    assert W_LOWER < lo < hi < W_BITS
    center = arb.const_euler().exp()*log_y
    error = arb("0.2")/log_y**2
    c_min, c_max = center*(1-error), center*(1+error)
    assert arb("33.51180") < c_min < c_max < arb("33.54966")
    print("Bounds for log2(W) and W/phi(W)", lo, hi, c_min, c_max)
    return c_min, c_max


def sizes():
    """Charge both a short qA in any row and witness failures at every rank."""
    two = arb(2)
    assert (N, HEIGHT) == (332_192_810, N+44)
    assert (LOWER, UPPER) == (110_732_167, 110_948_864)
    assert 3*LOWER > HEIGHT and UPPER+W_BITS < N
    assert N+23-UPPER-W_BITS >= K_BITS
    assert N+23-LOWER-W_LOWER+2 <= K_UPPER
    assert 2*B+3 < 2**25 and N*two.log() > 100_000_000*arb(10).log()
    assert (N+25)*two.log() < 100_000_008*arb(10).log()
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    short = ROWS*34*(1+two**(HEIGHT+1-2*LOWER))*two**(-W_LOWER)
    witness = COUNT*LEAVES*two**(1-BITS)
    assert short < two**-105_650_000 and witness < two**-470
    print("Short qA and missed-witness probability bounds", short, witness)


def position_bounds(c_min, c_max):
    """Use the inner and outer h intervals from the reciprocal density proof."""
    two = arb(2)
    w = (N-1)*two.log()
    assert w > arb(8*10**9).log()
    assert 16*T < 2**20 and K_BITS > 20 and 15*B > 16*T
    assert 3*16+1 < 4*(16-1)
    endpoint = 4*32/(840*w) + two**(45-100)
    assert endpoint + 2*T*two**(-K_BITS) < two**-28
    low = c_min*(1-two**-28)/(HEIGHT*two.log())
    high = c_max*(1+two**-28)*(1+two**-492)/w
    assert arb("1.45539912e-7") < low < high < arb("1.457043e-7")
    print("Single-position prime bounds", low, high)
    return low, high


def pair_bound(c_max):
    """Fix k and uncondition c, so the sieve itself handles the whole wheel."""
    two = arb(2)
    assert Z_BITS < N
    log_z = Z_BITS*two.log()
    log_j = K_UPPER*two.log()/(Y*arb(Y).log())
    assert log_j < arb("0.001252") and log_j.exp() < arb("1.003")
    rounding = c_max*(1+log_z)**2*two**(2*Z_BITS-W_LOWER)
    assert rounding < two**-379_000
    bound = 2*c_max**2*(1+two**-492)**2*arb("1.003")/log_z**2 + rounding
    assert bound < arb("4.029105e-13")
    print("Bounds for log J, rounding and an ordered pair", log_j, rounding, bound)
    return bound


def campaign():
    two = arb(2)
    alpha = arb("0.85")
    assert step_distribution(alpha) + discrepancy(alpha) < two**-38
    c_min, c_max = wheel_bounds()
    sizes()
    low, high = position_bounds(c_min, c_max)
    mean = T*low
    pairs = T*(T-1)*pair_bound(c_max)
    hit = mean - pairs/2
    single = mean - pairs
    empty = 1 - T*high
    assert arb("0.000717628815") < single < hit < 1
    assert arb("0.000722664188") < hit and arb("0.999271478594") < empty < 1
    assert ANY_ROWS <= ROWS and ANY_ROWS*T == 4_795_000 and COUNT == 5_640_000
    loss = two**-38 + two**-470 + two**-105_650_000
    success = 1 - (1-hit)**ANY_ROWS - loss
    singleton = ROWS*single*empty**(ROWS-1)
    double = comb(ROWS, 2)*single**2*empty**(ROWS-2)
    locate = singleton + double - loss
    assert success > arb("0.5000691514")
    assert locate > arb("0.5001281353")
    print("Mean lower, ordered pairs upper, hit, singleton, empty",
          mean, pairs, hit, single, empty)
    print("Prefix rows, positions and success lower", ANY_ROWS, ANY_ROWS*T, success)
    print("One and two singleton rows before losses", singleton, double)
    print("Locator rows, positions and success lower", ROWS, COUNT, locate)
    return success, locate


def control():
    """Exhaust a small unconditioned shift and check the Selberg weights exactly."""
    q, bound, cutoff, width, x, z = 101*103, 5, 7, 4, 2**26, 19
    modulus = 2*3*5*7*lcm(*range(1, width+1))
    height = 16*x
    start = (bound*x + q*modulus - 1)//(q*modulus)
    assert (modulus, start) == (2520, 13)
    units = projected = short = total_pairs = admitted_pairs = 0
    products = []
    for c in range(modulus):
        offset = 1+q*c
        admissible = gcd(offset, modulus) == 1
        units += admissible
        short += admissible and q*offset <= 2*height
        for k in range(start, 2*start):
            center = q*modulus*k
            row = [offset + center//d for d in range(1, width+1)]
            assert all(x < n < height < q**3 for n in row)
            if k == start:
                products.append(row[1]*row[2])
            if admissible and q*offset > 2*height:
                for d, n in enumerate(row, 1):
                    residue = (center//d - 1)*pow(q, -1, offset) % offset
                    assert 1 + q*residue == n
                    projected += 1
            hits = sum(fmpz(n).is_prime() for n in row)
            total_pairs += hits*(hits-1)
            if admissible:
                admitted_pairs += hits*(hits-1)
            else:
                assert hits == 0
    assert 0 < short < units and projected == (units-short)*start*width
    assert total_pairs == admitted_pairs == 4_808
    assert (units, short, projected) == (576, 4, 29_744)
    print("Toy shifts, admissible, short, projected labels, ordered prime pairs",
          modulus, units, short, projected, total_pairs)
    check_weights(products, start, q, cutoff, z)


def check_weights(products, start, q, cutoff, z):
    """Compare the direct sum of Selberg squares with its lcm expansion."""
    modulus = len(products)
    # For d=2,3 and k=13 the coincident roots include primes on both sides of Y.
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 101, 103)
    roots = {}
    for p in primes:
        count = sum(products[c] % p == 0 for c in range(p))
        expected = 0 if q % p == 0 else 1 + int(p > cutoff and start % p != 0)
        assert count == expected
        roots[p] = count
    indices = [f for f in range(1, z+1) if all(f % (p*p) for p in primes)]
    divisors = {f: [p for p in primes if f % p == 0] for f in indices}
    h = {f: prod(Fraction(roots[p], p-roots[p]) for p in divisors[f]) for f in indices}
    normalizer = sum(h.values())
    weights = {}
    for f in indices:
        numerator = prod(Fraction(p, p-roots[p]) for p in divisors[f])
        tail = sum(h[j] for j in indices if f*j <= z and gcd(f, j) == 1)
        weights[f] = (-1)**len(divisors[f])*numerator*tail/normalizer
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    main = expanded = 0
    counts = {}
    for f in indices:
        for g in indices:
            m = lcm(f, g)
            if m not in counts:
                counts[m] = sum(n % m == 0 for n in products)
            multiplicity = prod(roots[p] for p in primes if m % p == 0)
            expected = Fraction(modulus*multiplicity, m)
            assert abs(counts[m]-expected) <= multiplicity
            main += weights[f]*weights[g]*expected
            expanded += weights[f]*weights[g]*counts[m]
    direct = sum(sum(weights[f] for f in indices if n % f == 0)**2 for n in products)
    assert main == modulus/normalizer and direct == expanded
    assert direct >= sum(all(n % p for p in primes if p <= z) for n in products)
    assert (len(indices), len(counts)) == (13, 58)
    print("Toy sieve indices, lcms, main and exact weighted sums",
          len(indices), len(counts), main, direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    control()
    campaign()
