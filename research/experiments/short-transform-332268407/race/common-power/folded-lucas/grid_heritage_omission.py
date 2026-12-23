"""Prime search with one omitted step prime per column and one Euler power per row."""
from fractions import Fraction
from hashlib import sha256
from math import comb, gcd, prod
from random import Random
from statistics import median
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_radial_step import FILE, SIZE
from grid_radial_walk import saved_step
from grid_reciprocal_flat import N
from grid_strip_holdout import small_primes

F = LEAVES - 1
MIN_L = N - F * BITS
MAX_L = N - F * (BITS - 1) - 1
PRIME_BITS = 89
Y = 150_000_000
PLANS = ((LEAVES, 405), (8192, 9775))
YEAR = 365 * 86_400
BANDWIDTH = 320_000_000_000


def ticket_variance():
    """Average squared Fourier multiplier for a shared denominator, period 2^L."""
    two = arb(2)
    b = PRIME_BITS
    assert MAX_L + b < 222_000_000
    assert (b - 1) * two.log() > arb(8 * 10**9).log()
    assert 1 - 96 / (840 * (b - 1) * two.log()) > arb("0.99")
    pool = arb("0.99") * two**(b-1) / (b * two.log())
    return (1 + arb.pi()**2 / 4) * 222_000_000 / ((b - 1) * pool)


def euler_loss():
    """Union bound per candidate. Include the omitted prime among shared orders."""
    two = arb(2)
    root = two**(HEIGHT // 2)
    length = two**MIN_L
    harmonic = 1 + root.log()
    assert HEIGHT % 2 == 0
    omitted = two**-511 + 1/length
    shared = LEAVES * (harmonic + root/length) * two**-511
    cutoff = 512 + PRIME_BITS
    large = harmonic * two**(1 + PRIME_BITS - cutoff)
    bits = 1 << 22
    log_bound = 256 * (two**(arb(cutoff)/128) - 1)
    assert log_bound < 9600 * two.log() and 2*bits < HEIGHT//2
    small = two**(cutoff + 9600 - bits//128)
    outside = two**(PRIME_BITS + BITS + 2*bits) / length
    return omitted + shared + large + small + root/length + outside


def probability():
    two = arb(2)
    log2 = two.log()
    assert (F, MIN_L, MAX_L) == (216696, 221244458, 221461153)
    assert 3*(BITS - 1)*F > HEIGHT == N + 44
    assert N*log2 > 100_000_000*arb(10).log()
    assert (N+3)*log2 < 100_000_002*arb(10).log()
    alpha = arb("0.85")
    duplicates = step_distribution(alpha)
    discrepancy(alpha)  # same upper endpoint, fewer factors in each column
    assert F < LEAVES and LEAVES*2/(two**511-1) < two**-492
    relative = arb("0.05")*4/((N-1)*log2)**2 + two**(45-100)
    assert relative < two**-45
    lower = 2*(1-two**-45)/(HEIGHT*log2)
    upper = 2*(1+two**-45)*(1+two**-492)/((N-1)*log2)

    radical = 1
    weight = arb(1)
    for p in small_primes(512):
        if p == 2:
            continue
        if radical*p >= 2**511:
            break
        radical *= p
        weight *= arb(p)/(p-1)
    assert p == 383 and weight < arb("5.33057")
    sieve_bits = 110_600_000
    log_z = sieve_bits * log2
    pair = 8*weight*(1+two**-492)**2/log_z**2
    pair += (1+log_z)**2 * two**(2*sieve_bits-MIN_L)
    spectrum = ticket_variance()
    assert spectrum < arb("1.762e-18")
    print("Pair weight, pair probability bound, spectrum", weight, pair, spectrum)
    for columns, rows in PLANS:
        count = rows*columns
        hit = columns*lower - comb(columns, 2)*pair
        loss = duplicates + columns*two**-59 + count*euler_loss() + F*two**-511
        assert count*euler_loss() < two**-440
        probability = 1-(1-hit)**rows - comb(rows, 2)*spectrum*columns*upper - loss
        assert probability > arb("0.50")
        assert 1-(1-hit)**(rows-1) < arb("0.5")
        print("Columns, rows, labels, row hit, fresh success lower",
              columns, rows, count, hit.lower().str(14), probability.lower().str(16))
        traffic(columns, rows, weight, spectrum, upper)


def traffic(columns, rows, weight, spectrum, prime_upper):
    """Price a random prefix after free screening, deduplication and gcd exclusions."""
    two = arb(2)
    log_y = arb(Y).log()
    error = arb("0.05")/log_y**2
    assert Y >= 122568683 and (1+error)*Y < (MIN_L - 4_800_000)*two.log()
    mertens = arb.const_euler().exp()*log_y
    delta = arb("0.2")/log_y**2
    rounding = two**-4_800_000
    lo = 2/(mertens*(1+delta)) - rounding
    hi = 2/(mertens*(1-delta)) + rounding
    assert arb("0.0596") < lo < hi < arb("0.0597")
    total = columns*rows
    # The same wheel acts on both labels. Coincident roots only occur at
    # primes dividing the difference of the omitted primes.
    second = hi/columns + weight*hi**2 + rounding
    assert arb(Y)**19 > two**511
    same = (columns-1)*18*(hi/Y + rounding)
    # At most one prime above K divides a label. Up to K the sum of
    # probabilities is bounded by the harmonic sum over primes plus one.
    assert 2*MIN_L > HEIGHT
    assert (2 * MAX_L * two.log()).log()+2 < 22

    def cross_loss(cut):
        # Above cut, charge a common prime at both screened endpoints.
        theta_error = arb("0.05")/arb(cut).log()**2
        head = (hi + two**64*rounding)**2 * (1+3*theta_error)/(cut*arb(cut).log())
        tail = 22*(two**-64 + two**(-MIN_L))
        return (total-columns)*(head + tail + 22*spectrum)

    different = cross_loss(Y)
    removed = same + different
    budget = 8*BANDWIDTH*YEAR // (N*(N+510))
    assert budget == 731
    years = total*(lo-removed)*N*(N+510)/(8*BANDWIDTH*YEAR)
    # A subset free of primes through Z is used only to prove a lower tail.
    # The search still screens through Y. This charge covers all primes in (Y,Z].
    if columns == LEAVES:
        depth, threshold, tilt = 33, arb("0.018"), arb("1.58")
    else:
        depth, threshold, tilt = 35, arb("0.0375"), arb("0.37")
    z = 1 << depth
    harmonic = (1+error)*(arb(z).log()/log_y).log() + 2*error/log_y
    mean = lo - harmonic*hi - z*rounding - (columns-1)*18*(hi/z + rounding)
    slack = arb("0.00001")
    mgf = 1 - tilt*mean + tilt**2*second/2
    tail = spectrum/(4*slack**2) + ((threshold*tilt).exp()*(mgf+slack))**rows
    bound = tail + (cross_loss(z) + budget*prime_upper)/threshold + two**-40
    assert LEAVES*two**-59 + two**-419 < two**-40
    assert bound < (arb("0.000481") if columns == LEAVES else arb("0.000180"))
    print("Y-screen mean interval", (total*lo).lower().str(14), (total*hi).upper().str(14))
    print("Expected exclusions upper, retained lower, full-write years lower",
          (total*removed).upper().str(14), (total*(lo-removed)).lower().str(14),
          years.lower().str(14))
    print("Analytical depth, mean lower, second moment, tail, cross loss, prefix chance upper",
          depth, *(value.str(12) for value in (mean, second, tail, cross_loss(z), bound)))


def ranking():
    """All revealed masks and edge bits are constant on long linear progressions."""
    two = arb(2)
    assert max(t*r for t, r in PLANS) < 2**27
    budget = 8*BANDWIDTH*YEAR // (N*(N+510))
    for y, bits in ((4096, 0), (1 << 22, 0), (1 << 22, 100_000_000), (Y, 0)):
        log_y = arb(y).log()
        if y == Y:
            size = (arb(y)*(1+arb("0.05")/log_y**2)/two.log()).ceil().unique_fmpz()
        else:
            size = fmpz.primorial_ui(y).bit_length()
        length = MIN_L - int(size) - PRIME_BITS - 2*bits - 28 - 64
        assert length > 4_800_000 and y >= 2973
        ratio = arb.const_euler().exp()*log_y*(1+arb("0.2")/log_y**2)*(1+two**-492)
        marginal = 2*ratio/(length*two.log())
        required = (arb("0.5") - two**-63)/marginal
        print("Cut, edge bits, wheel bits upper, hidden bits, chance upper, necessary choices",
              y, bits, size, length, (budget*marginal + two**-63).upper().str(13),
              required.ceil().unique_fmpz())


def disclosure_control():
    """Check exact disclosure classes and the common lift on a reduced grid."""
    factors = (37, 41, 43, 47, 53)
    q = prod(factors)
    length, bits = 16, 2
    period, wheel, v = 1 << length, 30, 7
    tickets = [0, 3, 5, 6]
    modulus = v*wheel*(1 << bits)
    inverse = pow(v, -1, period)
    top_shift = (4*period*(q//min(factors))).bit_length() - bits
    seen = classes = 0
    for start in range(modulus):
        previous = None
        last = None
        for z in range(start, period-v, modulus):
            xs = [period + ((z+t)*inverse % period) for t in tickets]
            values = [1+2*x*(q//p) for x in xs for p in factors]
            if previous is not None:
                assert all(x-y == wheel << bits for x,y in zip(xs, previous, strict=True))
                assert [n % (wheel << bits) for n in values] == residues
            else:
                residues = [n % (wheel << bits) for n in values]
            high = [n >> top_shift for n in values]
            if last is not None:
                assert all(a >= b for a,b in zip(high, last, strict=True))
            classes += high != last
            previous, last = xs, high
            seen += 1
    assert (seen, classes) == (period-v, 3240)
    print("Disclosure check, starts, classes, labels", seen, classes, seen*len(tickets)*len(factors))


def addresses(length, z, v, tickets):
    """Return b,t such that v*x=b*2^length+z+t and 2^length <= x < 2^(length+1)."""
    period = 1 << length
    assert 0 <= z < period and 1 < v < period and v % 2
    inverse = pow(period, -1, v)
    offset = z % v
    distance = period - z
    rows = []
    for t in tickets:
        assert 0 <= t < v
        wrap = -(offset + t)*inverse % v
        if wrap == v-1 and t >= distance:
            wrap = -1
        rows.append((v + wrap, t))
    return rows


def full_screen():
    """Compute the trial mask without expanding the grid of giant numbers."""
    started = process_time()
    columns, count = PLANS[0]
    q = saved_step()  # checks the digest of the verified 573-seed certificates
    data = np.frombuffer(FILE.read_bytes(), np.uint8).reshape(columns, SIZE)
    packed = data[:, -64:].copy()
    factors = [int.from_bytes(row, "big") for row in packed]
    length = N - (q // max(factors)).bit_length()
    assert MIN_L <= length <= MAX_L
    rng = Random(2310)
    z = rng.getrandbits(length)
    v = 2**PRIME_BITS - 1
    assert fmpz(v).is_prime()
    tickets = [rng.randrange(v) for _ in range(count)]
    assert len(set(tickets)) == count
    rows = addresses(length, z, v, tickets)
    # Equality across columns would approximate z/2^L by a rational with
    # denominator < 2^511 and error < 2^(601-L). Exclude it using a prefix.
    prefix = Fraction(z >> (length - 1200), 1 << 1200)
    nearest = prefix.limit_denominator(1 << 511)
    assert length > 1801 and abs(prefix - nearest) > Fraction(1, 1 << 1199)

    cutoff = 4096
    wheel = int(fmpz.primorial_ui(cutoff))
    period = pow(2, length, wheel)
    start = int(g.mpz(z) % wheel)
    scale = -2 * int(q % wheel) * pow(v, -1, wheel) % wheel
    forbidden = [scale*(b*period + start + t) % wheel for b, t in rows]
    # Every prime checks p_i == -2 Q x (mod p). Each residue has a bit set
    # for every row struck there. Dot products are exact below 2^53.
    limbs = packed.view(">u4").astype(np.float64)
    assert limbs.shape == (columns, 16) and 16*2**32*cutoff < 2**53
    alive = np.full((columns, (count+7)//8), 255, dtype=np.uint8)
    if count % 8:
        alive[:, -1] = (1 << (count % 8)) - 1
    row_id = np.arange(count)
    columns_mod = np.empty(columns, dtype=np.int64)
    for p in small_primes(cutoff):
        if p == 2:
            continue
        weights = np.array([pow(2, 32*j, p) for j in range(15, -1, -1)], dtype=np.float64)
        columns_mod[:] = limbs @ weights
        columns_mod %= p
        masks = np.full((p, alive.shape[1]), 255, dtype=np.uint8)
        hits = np.array([a % p for a in forbidden])
        np.bitwise_and.at(masks, (hits, row_id//8), (255 ^ (1 << (row_id % 8))).astype(np.uint8))
        alive &= masks[columns_mod]
        if p in (67, 719, 4093):
            print("Full grid cutoff and survivors", p, int(np.bitwise_count(alive).sum()))

    # Independently reconstruct selected x values by modular division. For
    # each, evaluate the original progression directly against the whole wheel.
    period = g.mpz(1) << length
    z_big = g.mpz(z)
    inverse = g.invert(v, period)
    base = 2*int(q % wheel)
    sample = [0, 1, count//2, count-1]
    sample_columns = list(range(0, columns, 89)) + [columns-1]
    for row in sample:
        b, t = rows[row]
        x = period + g.f_mod_2exp((z_big+t)*inverse, length)
        assert v*x == b*period + z_big+t
        scaled = base*int(x % wheel) % wheel
        for i in sample_columns:
            small = (1 + scaled*pow(factors[i], -1, wheel)) % wheel
            marked = int(alive[i, row//8]) >> (row % 8) & 1
            assert marked == (gcd(small, wheel) == 1)
    digest = sha256(alive.tobytes()).hexdigest()
    number = int(np.bitwise_count(alive).sum())
    print("Q bits, L, direct wheel comparisons, exclusions", q.bit_length(), length,
          len(sample)*len(sample_columns), columns*count-number)
    assert (length, number) == (221340436, 11_486_880)
    assert digest == "c6335c29ded0ed423df58d035b9338c365ad43e83fe2e67f37b494ad0f49091e"
    print("Mask SHA-256", digest)
    print("Full grid CPU seconds", process_time()-started)


def prune(rows):
    """Coalesce repeats before simultaneously dropping noncoprime labels."""
    unique = {}
    for row, entries in enumerate(rows):
        for column, n in enumerate(entries):
            unique.setdefault(n, (row, column))
    product = prod(unique, start=g.mpz(1))
    result = [[] for _ in rows]
    for n, (row, column) in unique.items():
        if g.gcd(n, product//n) == 1:
            result[row].append((column, n))
    return result


def join_words(moduli, values):
    """Combine one modular value per nonempty row by CRT."""
    value, modulus = g.mpz(0), g.mpz(1)
    for n, y in zip(moduli, values, strict=True):
        value += modulus * ((y-value)*g.invert(modulus, n) % n)
        modulus *= n
    return value


def compare(factors, length, z, v, tickets, repeats):
    q = prod(factors)
    rows = addresses(length, z, v, tickets)
    period = 1 << length
    xs = [period + (z+t)*pow(v, -1, period) % period for t in tickets]
    assert all(v*x == b*period + z+t for x, (b,t) in zip(xs, rows, strict=True))
    raw = [[1 + 2*x*(q//p) for p in factors] for x in xs]
    assert (q//max(factors))**3 > max(map(max, raw))
    assert max(map(max, raw)) < 8*min(map(min, raw))
    prime = {n for line in raw for n in line if fmpz(n).is_prime()}
    groups = [(r, line) for r, line in enumerate(prune(raw)) if line]
    cells = [(r, i, n) for r, line in groups for i, n in line]
    assert prime <= {n for _, _, n in cells}

    def direct():
        return [g.powmod(2, n//2, n) for _, _, n in cells]

    def per_row():
        output = []
        for r, line in groups:
            modulus = prod((n for _, n in line), start=g.mpz(1))
            residue = g.powmod(2, v*q*xs[r], modulus)
            output.extend(residue % n for _, n in line)
        return output

    def joined():
        moduli = [prod((n for _, n in line), start=g.mpz(1)) for _, line in groups]
        high = [g.powmod(2, rows[r][0], m) for (r,_), m in zip(groups, moduli, strict=True)]
        low = [g.powmod(2, rows[r][1], m) for (r,_), m in zip(groups, moduli, strict=True)]
        value = join_words(moduli, high)
        correction = join_words(moduli, low)
        modulus = prod(moduli)
        for bit in range(length-1, -1, -1):
            value = (value*value % modulus) << ((z >> bit) & 1)
        value = g.powmod(value*correction % modulus, q, modulus)
        return [value % n for _, _, n in cells]

    times = {method: [] for method in (direct, per_row, joined)}
    results = {}
    for j in range(repeats):
        methods = list(times)
        for method in methods[j % 3:] + methods[:j % 3]:
            start = process_time()
            results[method] = method()
            times[method].append(1000*(process_time()-start))
    assert results[joined] == results[per_row]
    assert results[joined] == [pow(2, v*factors[i]*(n//2), n) for _, i, n in cells]
    hits = set()
    for (_, i, n), value in zip(cells, results[joined], strict=True):
        sign = 1 if n % 8 in (1, 7) else n-1
        if value == sign:
            hits.add(n)
        if n in prime:
            parts = factors[:i]+factors[i+1:]
            assert any(verify(n, parts, a) for a in range(2, 64))
    assert prime <= hits
    direct_hits = {n for (_, _, n), value in zip(cells, results[direct], strict=True)
                   if value == (1 if n % 8 in (1, 7) else n-1)}
    assert prime <= direct_hits <= hits
    if repeats > 1:
        print("Max bits, raw, distinct retained, primes, Euler hits, direct/row/join CPU ms",
              max(map(max, raw)).bit_length(), len(rows)*len(factors), len(cells),
              len(prime), len(hits), *(round(median(samples), 5) for samples in times.values()))
    return len(cells), len(prime), len(hits)


def controls():
    totals = np.zeros(3, dtype=np.int64)
    for factors in ((37, 41, 43, 47, 53), (67, 71, 73, 79, 83)):
        for length in (7, 11, 15):
            for z in (0, 7, 1 << (length-1), (1 << length)-1):
                totals += compare(factors, length, z, 113, [*range(0,113,2), 0], 1)
    print("Edge cases retained, prime, Euler hits", totals)
    assert tuple(totals) == (1402, 595, 595)
    assert addresses(7, 127, 113, [1]) == [(112, 1)]
    rng = Random(2310)
    for bits, expected in ((9, (42, 2, 2)), (17, (48, 3, 3)), (31, (48, 1, 1))):
        start = 1 << (bits-1)
        factors = tuple(n for n in range(start+1, start+500, 2) if fmpz(n).is_prime())[:8]
        length = 13*(bits-1)
        v = 65_521
        assert compare(factors, length, rng.getrandbits(length), v, rng.sample(range(v), 32), 5) == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    probability()
    ranking()
    disclosure_control()
    controls()
    full_screen()
