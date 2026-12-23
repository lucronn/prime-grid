"""Check surviving reciprocal poles and bound cancellation on nearby packed grids."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_axis_packed import CUTOFF, DEPTH, OFF, choices, prefix_bounds
from grid_axis_window import records
from grid_eisenstein_wheel import balanced, product, segments


K = 114_371_854
POSITIONS = 1 << DEPTH
SCALES = 1 << 128
WHEEL_END = 1 << 18
ROUNDING = 1 << 42


def sieve_data():
    """Rebuild F and round up the largest possible sum of exceptional densities."""
    split = []
    count = rounded = 0
    for block in segments(CUTOFF):
        split.append(product(block[block % 4 == 1].tolist()))
        if count < POSITIONS:
            primes = block[block > WHEEL_END][:POSITIONS-count]
            if len(primes):
                count += len(primes)
                rounded += int(((ROUNDING+primes-1)//primes).sum())
                last = int(primes[-1])
    assert count == POSITIONS and (last, rounded) == (149_381_411, 1_807_864_354_512)
    f = balanced(split)
    assert sha256(f.to_bytes((f.bit_length()+7)//8, "big")).hexdigest() == (
        "1a27312fd0e7e294f78bf97aabe8243bfa18ec3f1b703898f51cb8d4934446c2")
    print("Exceptional-prime cutoff, rounded numerator", last, rounded)
    return f, Fraction(rounded, ROUNDING)


def lifted_residues(f, weights, rows):
    """Reduce the full-grid sum multiplied by each observed prime modulo that prime."""
    groups = defaultdict(list)
    for p, index in rows:
        groups[p].append(index)
    modulus = prod(mpz(p)**2 for p in groups)
    f %= modulus
    weights = [w % modulus for w in weights]
    for p, indices in groups.items():
        square = p*p
        base = pow(2, K, square)*int(f % square)**2 % square
        residues = [int(w % square) for w in weights]
        units = []
        for j in indices:
            t = prod(a if j >> i & 1 else OFF for i, a in enumerate(residues))
            residue = (1+base*(t % square)**2) % square
            assert residue and residue % p == 0
            units.append(residue//p)
        scaled = sum(pow(u, -1, p) for u in units) % p
        assert scaled
        if len(indices) == 3:
            print("Triple, indices, units, scaled sum", p, indices, units, scaled)
    counts = Counter(map(len, groups.values()))
    assert counts == {1: 453, 2: 29, 3: 1}
    print("Multiplicity, local denominator bits", counts, prod(groups).bit_length())


def lengths(*factors):
    """Enclose the logarithm of 1 + 2^K times the square of an integer product."""
    lower = upper = arb(K)*arb(2).log()
    for value in factors:
        shift = max(0, value.bit_length()-120)
        top = int(value >> shift)
        lower += 2*(arb(top).log()+shift*arb(2).log())
        upper += 2*(arb(top+1).log()+shift*arb(2).log())
    result = []
    for base in (2, 10):
        lo = (lower/arb(base).log()).floor()
        hi = (upper/arb(base).log()).floor()
        assert lo == hi
        result.append(1+int(lo.unique_fmpz()))
    return tuple(result)


def difference_bound(depth):
    """Sum 350 times the differing bit count plus the larger mask plus three."""
    m = 1 << depth
    hamming = depth*m*m//4
    larger = m*(5*(m*m-1)//3-(m-1))//8
    return 350*hamming+larger+3*comb(m, 2)


def scale_bounds(f, weights, deletions, sigma):
    first = mpz(OFF)**DEPTH
    last = prod(weights)
    r = mpz(int(fmpz.primorial_ui(WHEEL_END)))
    xmax = 1+(SCALES-1)*r
    width = xmax.bit_length()
    smallest = lengths(f, first)
    largest = lengths(f, last)
    scaled = lengths(f, last, xmax)
    assert smallest == (332_192_811, 100_000_001)
    assert largest == (340_581_418, 102_525_223)
    assert scaled == (341_336_060, 102_752_393)
    assert (r.bit_length(), width) == (377_193, 377_321)
    assert (first**2).bit_length() == 8050 and (last**2).bit_length() <= 8_396_659
    assert 3*K-largest[0] > 4*width+2
    low, high = prefix_bounds(f*f, K, weights, OFF)
    assert low > 0 and high+DEPTH+1 < 1 << 64
    print("R bits, x bits, original prefixes", r.bit_length(), width, low, high)
    print("Minimum and maximum (bits, digits)", smallest, scaled)

    # For each position the unsafe scales are all multiples of one prime > WHEEL_END.
    # The first three inclusion-exclusion terms bound the union over those primes.
    assert 0 < sigma < 1
    rounding = Fraction(sum(comb(POSITIONS, i) for i in (1, 2, 3)), SCALES)
    unsafe = sigma-sigma**2/2+sigma/(2*WHEEL_END)+sigma**3/6+rounding
    total = difference_bound(DEPTH)
    expected = 4*total*(Fraction(1, CUTOFF)+Fraction(1, SCALES))
    minimum = (smallest[0]-1)*(POSITIONS-deletions)
    loss = expected/minimum
    good = 1-unsafe-10*loss
    floor_bits = minimum*9//10
    years = Fraction(floor_bits*340_589_466, 8*320_000_000_000*365*86_400)
    assert good > Fraction(650_143, 1_000_000)
    assert floor_bits > 313_470_000_000_000*8 and years > 10_579
    print("Sigma, unsafe fraction upper bounds", float(sigma), float(unsafe))
    print("Sum of difference bounds, mean bit loss bound, fraction", total,
          float(expected), float(loss))
    print("Good fraction, bits, decimal TB, dense write years",
          float(good), floor_bits, floor_bits/8e12, float(years))


def reduced():
    """Exercise exceptional scales and all prime-product readouts on a small grid."""
    for depth in range(1, 8):
        direct = sum(350*(i ^ j).bit_count()+(j & ~i)+3
                     for i, j in combinations(range(1 << depth), 2))
        assert direct == difference_bound(depth)
    tags = (1, 5, 11, 55, 79, 395, 869, 4345)
    f = ((1 << 30)+1)//13
    q = 1 << 60
    scales = range(1, 256, 6)
    threshold = q >> 17
    unsafe = defaultdict(list)
    loss = 1
    prime_count = cancellations = 0
    for x in scales:
        labels = [1+q*(f*x*t)**2 for t in tags]
        assert max(labels)//q**2+1 < threshold
        failed = False
        for j, t in enumerate(tags):
            delta = (f*x*t)**2 % q
            if delta < threshold:
                failed = True
                unsafe[j].append((x, Fraction(delta, x*x)))
        denominator = sum(Fraction(1, n) for n in labels).denominator
        loss *= prod(labels)//denominator
        cancellations += denominator < lcm(*labels)
        if failed:
            continue
        primes = [n for n in labels if fmpz(n).is_prime()]
        prime_count += len(primes)
        exponent = q//2*(f*x*tags[0]*tags[-1])**2
        assert gcd(denominator, pow(3, exponent, denominator)+1) == prod(primes)
    exceptional = sorted({x for entries in unsafe.values() for x, _ in entries})
    assert exceptional == [13, 91, 169, 247]
    for entries in unsafe.values():
        assert len({ratio for _, ratio in entries}) == 1
        assert all(x % 13 == 0 for x, _ in entries)
    differences = prod(v*v-u*u for u, v in combinations(tags, 2))
    assert pow(differences, 4*((len(scales)+4)//5), loss) == 0
    assert prime_count == 14 and cancellations == 1
    print("Reduced scales, exceptional scales, primes, cancellations",
          len(scales), exceptional, prime_count, cancellations)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    reduced()
    f, sigma = sieve_data()
    weights = choices(DEPTH, OFF, 48)
    rows = records().tolist()
    lifted_residues(f, weights, rows)
    scale_bounds(f, weights, len(rows), sigma)
    print("Single-thread CPU seconds", process_time()-start)
