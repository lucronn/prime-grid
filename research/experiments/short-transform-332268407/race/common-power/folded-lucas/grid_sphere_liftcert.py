"""Two geometric evaluations and a short locator for the certified prime grid."""
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, gcd, prod
from random import Random
from statistics import median
import sys
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import discriminant_allows_prime, order_checks, verify
from grid_radial_chirp import geometric_blocks
from grid_radial_common_budget import BANDWIDTH, YEAR
from grid_radial_step import FILE, SIZE, check
from grid_radial_walk import saved_step
from grid_reciprocal_flat import (
    ANY_ROWS, COUNT, HEIGHT, MIN_W, N, ROWS, SAVED_Y, T, TRIALS, campaign,
)
from grid_sphere_shortcount import interval_count


@dataclass(frozen=True)
class Grid:
    v: int
    z: int
    width: int
    # Ticket and wrap, recorded once per row.
    rows: tuple


def layout(wheel, v, z, tickets, width):
    if not (0 <= z < wheel and 0 < v < wheel and width > 0):
        raise ValueError("Invalid layout")
    inverse = pow(int(wheel % v), -1, v)
    boundary = int(min(v, wheel-z))
    z_low = int(z % v)
    rows = []
    for t in tickets:
        if not 0 <= t < v:
            raise ValueError("Ticket out of range")
        wrap = -(z_low+t)*inverse % v
        if wrap == v-1 and t >= boundary:
            wrap = -1
        rows.append((t, wrap))
    return Grid(v, z, width, tuple(rows))


def labels(q, wheel, grid):
    """For reduced controls only. Use the inverse definition independently."""
    inverse = pow(grid.v, -1, wheel)
    for t, wrap in grid.rows:
        c = (grid.z+t)*inverse % wheel
        assert grid.v*c == grid.z+t+wrap*wheel
        for d in range(1, grid.width+1):
            yield (t, d), 1+q*(c+wheel*d)


def collision(grid, wheel, r):
    """A multiple of r among the multipliers h_i can cancel a prime."""
    inverse = pow(int(wheel % r), -1, r)
    step = pow(grid.v, -1, r)
    z_low = int(grid.z % r)
    for t, wrap in grid.rows:
        first = (-(z_low+t)*inverse-wrap)*step % r
        if (first or r) <= grid.width:
            return True
    return False


def products(grid, r, unit, start, jump, modulus, direct=False):
    """Given the three shared powers, compute both products up to the same scale."""
    starts = []
    for t, wrap in grid.rows:
        term = start*pow(unit, t, modulus) % modulus
        starts.append(term*pow(jump, grid.v+wrap, modulus) % modulus)
    ratio = pow(jump, grid.v, modulus)

    def product(values, ratio):
        if direct:
            value = fmpz(1)
            for term in values:
                for _ in range(grid.width):
                    value = value*(1-term) % modulus
                    term = term*ratio % modulus
            return value, 1
        blocks, scale = geometric_blocks([-x for x in values], ratio, modulus, grid.width)
        value = fmpz(1)
        for block in blocks:
            value = value*block % modulus
        return value, scale

    bottom, scale = product(starts, ratio)
    raised = [pow(x, r, modulus) for x in starts]
    top, raised_scale = product(raised, pow(ratio, r, modulus))
    # The cross scales agree even if the common base is a nonunit.
    return top*scale % modulus, bottom*raised_scale % modulus, scale*raised_scale % modulus


def projected(grid, r, unit, start, jump, modulus):
    top, bottom, _ = products(grid, r, unit, start, jump, modulus)
    numerator = top.gcd(modulus)
    denominator = bottom.gcd(modulus)
    answer, rem = divmod(numerator, denominator)
    assert rem == 0
    return answer


def separate(numbers, r, v, base):
    """One order test per candidate."""
    hits = fmpz(1)
    for n in numbers:
        x = pow(fmpz(base), v*((n-1)//r), n)
        if pow(x, r, n) == 1 and (x-1).gcd(n) == 1:
            hits *= n
    return hits


def shared(grid, q, r, wheel, base, numbers):
    if collision(grid, wheel, r):
        return separate(numbers, r, grid.v, base)
    modulus = prod(numbers, start=fmpz(1))
    unit = pow(fmpz(base), q//r, modulus)
    start = pow(unit, grid.z, modulus)
    jump = pow(unit, wheel, modulus)
    return projected(grid, r, unit, start, jump, modulus)


def literal(numbers, r, v, base, modulus):
    """Cross-check the shared arithmetic even on exceptional inputs."""
    top = bottom = fmpz(1)
    for n in numbers:
        x = pow(fmpz(base), v*((n-1)//r), modulus)
        top = top*(1-pow(x, r, modulus)) % modulus
        bottom = bottom*(1-x) % modulus
    return top.gcd(modulus)//bottom.gcd(modulus)


def separated(s, wheel, v, width):
    """Check a whole rectangle for unique representation by t+W*y modulo s."""
    x_max = 2*(v-1)
    y_max = 2*(width+1)*v
    step = int(wheel % s)
    return x_max < s and interval_count(y_max, step, step+x_max, s, 2*x_max) == 0


def recover_pair(value, s, wheel, v, width, count):
    """Invert x+W*y on a separated rectangle via prefix counts."""
    x_max = count*(v-1)
    upper = count*(width+1)*v
    step = int(wheel % s)
    if interval_count(upper+1, -step, value, s, x_max) != 1:
        raise ValueError("No unique small coordinate pair")
    lower = 0
    while lower < upper:
        mid = (lower+upper)//2
        if interval_count(mid+1, -step, value, s, x_max):
            upper = mid
        else:
            lower = mid+1
    return (value-step*lower) % s, lower


def decode(value, count, coefficient, s, wheel, grid):
    """Read the first two elementary symmetric functions in h from three s-digits."""
    if count not in (0, 1, 2) or coefficient % s or (coefficient//s) % s == 0:
        raise ValueError("Unsupported count or coefficient")
    if not separated(s, wheel, grid.v, grid.width):
        raise ValueError("Wheel has an ambiguous short projection")
    if count == 0:
        if value % s**3 != 1:
            raise ValueError("Inconsistent empty grid")
        return []
    if value % s != 1:
        raise ValueError("Inconsistent count")
    reduced = (value-1)//s*pow(coefficient//s, -1, s*s) % (s*s)
    v, z = grid.v, int(grid.z % (s*s))
    total = (v*reduced-count*z) % s
    x, y = recover_pair(total, s, wheel, v, grid.width, count)
    h_sum = (count*z+x+int(wheel % (s*s))*y)*pow(v, -1, s*s) % (s*s)
    if count == 1:
        if h_sum != reduced:
            raise ValueError("Inconsistent singleton")
        roots = [h_sum % s]
    else:
        h_prod = (reduced-h_sum)//s*pow(coefficient//s, -1, s) % s
        gap = int(fmpz((h_sum*h_sum-4*h_prod) % s).sqrtmod(s))
        roots = [(h_sum+sign*gap)*pow(2, -1, s) % s for sign in (-1, 1)]
    wraps = dict(grid.rows)
    hits = []
    for h in roots:
        t, y = recover_pair((v*h-z) % s, s, wheel, v, grid.width, 1)
        if t not in wraps:
            raise ValueError("Missing row")
        d, rem = divmod(y-wraps[t], v)
        if rem or not 1 <= d <= grid.width:
            raise ValueError("Invalid column")
        hits.append((t, d))
    return sorted(hits)


def lifted(value, r, s, q, wheel, grid):
    """Read the count and remove its r^count factor before decoding."""
    counts = [i for i in range(3) if pow(r, i, s) == value % s]
    if len(counts) != 1:
        raise ValueError("Count is outside the unambiguous range")
    count = counts[0]
    coefficient = (r-1)*int((q//r) % (s**3))
    return decode(value*pow(r, -count, s**3) % (s**3), count, coefficient, s, wheel, grid)


def product_hits(value, s, q, wheel, grid):
    boundary = q*wheel
    if value == 1:
        count = 0
    elif value < boundary**2:
        count = 1
    elif value < boundary**3:
        count = 2
    else:
        raise ValueError("More than two hits")
    return decode(int(value % (s**3)), count, int(q % (s**3)), s, wheel, grid)


def chain_pair():
    with FILE.open("rb") as stream:
        records = [stream.read(SIZE) for _ in range(2)]
    seeds = {int.from_bytes(record[1:5], "big") for record in records}
    assert seeds == {391_583_741, 517_636_837}
    assert all(fmpz(seed).is_prime() for seed in seeds)
    return tuple(int(check(record, seeds)) for record in records)


def example():
    """One nuisance column can erase the sole prime at a different column."""
    q, r, wheel, base, v = 899, 29, 2310, 770835, 13
    grid = layout(wheel, v, v*194 % wheel, [0], 4)
    numbers = [n for _, n in labels(q, wheel, grid)]
    assert numbers == [2251097, 4327787, 6404477, 8481167]
    assert collision(grid, wheel, r)
    assert literal(numbers, r, v, base, fmpz(prod(numbers))) == 1
    assert shared(grid, q, r, wheel, base, numbers) == 6404477
    assert verify(6404477, (29, 31), base)
    print("Denominator interference resolved at prime", 6404477)


def reduced():
    rng = Random(5_490_000)
    r, s = 2**31-1, 2**31-19
    assert fmpz(r).is_prime() and fmpz(s).is_prime()
    q, wheel, v = r*s, int(fmpz.primorial_ui(23)), 101
    counts = Counter()
    for trial in range(160):
        z = rng.randrange(wheel) if trial else wheel-1
        tickets = [t for t in range(v) if gcd(v+q*(z+t), wheel) == 1]
        rng.shuffle(tickets)
        tickets = tickets[:1+trial%5]
        if trial % 11 == 0:
            tickets.append(tickets[0])
        grid = layout(wheel, v, z, tickets, 1+trial%6)
        cells = list(labels(q, wheel, grid))
        numbers = [n for _, n in cells]
        base = rng.randrange(2, min(numbers))
        result = shared(grid, q, r, wheel, base, numbers)
        assert not collision(grid, wheel, r)
        assert result == literal(numbers, r, v, base, fmpz(prod(numbers)))
        assert result == separate(numbers, r, v, base)
        hits = sorted(cell for cell, n in cells if fmpz(n).is_prime())
        assert result == prod(n for _, n in cells if fmpz(n).is_prime())
        assert hits == sorted(cell for cell, n in cells if verify(n, (r, s), base))
        counts["positions"] += len(cells)
        counts[len(hits)] += 1
        if len(hits) <= 2:
            found = product_hits(result, s, q, wheel, grid)
            assert found == hits
            # Deduplicate tickets before forming the lifted count. Compare against
            # a local count that includes every prime power in the reduced product.
            distinct = dict(cells)
            value = prod(1+(r-1)*distinct[cell] for cell in set(found))
            factors = Counter()
            for n in distinct.values():
                for p, e in fmpz(n).factor():
                    if (p-1) % r == 0:
                        factors[int(p)] += e
            assert value == prod(1+(r-1)*p**e for p, e in factors.items())
            assert lifted(value % (s**3), r, s, q, wheel, grid) == sorted(set(hits))
    print("Reduced grids by hit count", dict(counts))


def nonunits():
    """Include a zero base, shared factors, negative wraps and prime-power moduli."""
    q, r, wheel, v = 899, 29, 2310, 13
    grid = layout(wheel, v, wheel-1, (1, 3, 3, 11), 4)
    assert grid.rows[0][1] == -1
    numbers = [n for _, n in labels(q, wheel, grid)]
    checks = 0
    for modulus in (8, 121, 121*451, 6404477**2, prod(numbers)):
        for base in (0, 2, 11, 22, 71, 121, 6404477):
            p = fmpz(modulus)
            unit = pow(fmpz(base), q//r, p)
            got = projected(grid, r, unit, pow(unit, grid.z, p), pow(unit, wheel, p), p)
            assert got == literal(numbers, r, v, base, p)
            checks += 1
    print("Scaled-product checks", checks)


def benchmark():
    """Compare all arithmetic with the same two certified 512-bit factors."""
    r, s = chain_pair()
    q, wheel, v = r*s, int(fmpz.primorial_ui(179)), 2**64-59
    rng = Random(391583741)
    z = rng.randrange(wheel)
    tickets = []
    while len(tickets) < 8:
        t = rng.randrange(v)
        if gcd(v+q*(z+t), wheel) == 1:
            tickets.append(t)
    # Second group of four rows contains two primes.
    grid = layout(wheel, v, z, tickets[4:], 4)
    cells = list(labels(q, wheel, grid))
    numbers = [n for _, n in cells]
    # chain_pair has already verified the two prime certificates.
    assert r != s and all((n-1) % q == 0 and 2 < n < q**3 for n in numbers)
    hits = sorted(cell for cell, n in cells if order_checks(n, (r, s), 2)
                  and discriminant_allows_prime((n-1)//q, q))
    assert hits == [(1688833597856057448, 1), (16241814842617558362, 2)]
    assert all(fmpz(n).is_probable_prime() == (cell in hits) for cell, n in cells)
    for cell, n in cells:
        if cell in hits:
            assert n < q*q and pow(2, n-1, n) == 1
            assert all(gcd(pow(2, (n-1)//p, n)-1, n) == 1 for p in (r, s))
            print("Decimal SHA-256", cell, sha256(str(n).encode()).hexdigest())
    assert not collision(grid, wheel, r)
    truth = prod(n for cell, n in cells if cell in hits)
    timings = [[], []]
    for run in range(5):
        for group in (run%2, 1-run%2):
            start = process_time()
            if group:
                result = shared(grid, q, r, wheel, 2, numbers)
            else:
                result = separate(numbers, r, v, 2)
            timings[group].append(1000*(process_time()-start))
            assert result == truth
    assert product_hits(result, s, q, wheel, grid) == hits
    print("Certified hits (ticket, column, bits, digits)",
          [(t, d, n.bit_length(), len(str(n))) for (t, d), n in cells if (t, d) in hits])
    print("Median separate and shared CPU ms", *map(median, timings))


def bounds():
    first, both = campaign()
    two = arb(2)
    assert MIN_W > 221_000_000 and HEIGHT//2 < MIN_W
    guard = TRIALS*T*(two**-511+two**(-MIN_W))
    assert guard < two**-483
    # 200,000 cutoffs, short differences of y and t, candidate divisors per integer.
    assert 200_000 < 2**18 and 2*(T+1)*2**64 < 2**78
    assert 222_000_080//511 < 2**19
    bad_projection = two**(18+78+67+19-454)
    assert bad_projection == two**-272
    repeats = arb(comb(TRIALS, 2))/2**63
    assert first-guard > arb("0.5000346186")
    locator = both-guard-bad_projection-repeats
    assert locator > arb("0.5000341990")
    print("Guard, duplicate-ticket charge, lower bound for a lifted read",
          guard, repeats, locator)
    # Specializing affine inputs on each wrap interval leaves a fixed rational.
    assert 2**64+TRIALS+2 < 2**65 and TRIALS*T < 2**28
    assert 1+2**512*(2**60+1) < N*2**544
    margin = MIN_W-(544+28+65+TRIALS+80)
    assert margin == 221_193_229
    print("Order-probe depth + side-bit threshold", margin)
    for size in (ANY_ROWS*T, COUNT):
        dense = (N*size+7)//8
        # Binary powers q/r and W. Include only a read and write per squaring.
        squares = N-513
        years = 2*squares*dense/(BANDWIDTH*YEAR)
        print("Positions, minimum dense bytes, years of traffic", size, dense, years)


def small_rings():
    cases = 0
    for r in (3, 5, 7, 11):
        for n in range(3, 80, 2):
            if n % r == 0:
                continue
            high = [int(p)**e for p, e in fmpz(n).factor() if (p-1) % r == 0]
            expected = prod(1+(r-1)*pe for pe in high)
            roots = 0
            for x in range(n*n):
                phi = sum(pow(x, i, n*n) for i in range(r))
                roots += x*phi**2 % (n*n) == 0
            assert roots == expected
            cases += 1
    print("Literal lifted root counts", cases)


def specialization():
    """Exhaust shifts and validate a rational probe in the candidate rings."""
    wheel, v, q, r = 2310, 13, 29*31, 29
    tickets = (0, 1, 4, 9)
    passed = observed = first = 0
    for z in range(wheel):
        grid = layout(wheel, v, z, tickets, 4)
        rows = dict(grid.rows)
        starts = {t: (z+t)*pow(v, -1, wheel) % wheel for t in tickets}
        for (t, d), n in labels(q, wheel, grid):
            if not fmpz(n).is_prime():
                continue
            # Each other start differs by a fixed offset on a wrap interval.
            # Replace c_t by -W*d - 1/q, with common denominator q.
            offset = starts[tickets[-1]]-starts[t]
            c_num = -q*wheel*d-1
            z_num = v*c_num-q*(t+rows[t]*wheel)
            numerator = z_num+2*(c_num+q*offset)+q
            probe = z+2*starts[tickets[-1]]+1
            assert (q*probe-numerator) % n == 0
            if pow(probe, r, n) == 1 and probe % n != 1:
                assert numerator != q and (numerator**r-q**r) % n == 0
                passed += 1
            # Include a full-power positive control at the same prime.
            witness = pow(2, (n-1)//r, n)
            if witness != 1:
                assert pow(witness, r, n) == 1 and (witness**r-1) % n == 0
                first += 1
            observed += 1
    assert observed >= first > 0
    print("Specialized prime positions, short-probe and full-power hits", observed, passed, first)


def synthetic(q, r, s, wheel, v):
    """Use only short projections for the decoding stage, including edge wraps."""
    modulus = s**3
    assert separated(s, wheel, v, T)
    # z = W-1 forces the wrap of ticket one to be negative.
    grid = layout(wheel, v, wheel-1, (0, 1, v-1), T)
    assert grid.rows[1][1] == -1
    low = Grid(v, int(grid.z % modulus), T, grid.rows)
    short_w = int(wheel % modulus)
    short_q = int(q % (r*modulus))
    values = {}
    for t, wrap in grid.rows:
        for d in (1, T):
            h = (low.z+t+short_w*(wrap+v*d))*pow(v, -1, modulus) % modulus
            values[t, d] = (1+short_q*h) % modulus
    checks = 0
    for count in range(3):
        for cells in combinations_with_replacement(values, count):
            value = prod(1+(r-1)*values[cell] for cell in cells) % modulus
            assert lifted(value, r, s, short_q, short_w, low) == list(cells)
            checks += 1
    print("Synthetic decoder checks, modulus bits", checks, modulus.bit_length())


def full_control(check_wheel=False):
    """Test at real grid height with a known exceptional 545-bit divisor."""
    r, s = chain_pair()
    q = saved_step()
    wheel = fmpz.primorial_ui(SAVED_Y)
    v, ell = 2**64-59, 4999
    assert fmpz(v).is_prime() and fmpz(ell).is_prime()
    assert wheel.bit_length() == 221_339_945 and wheel % (ell*ell) != 0
    assert q % r == q % s == 0
    synthetic(q, r, s, wheel, v)
    # Force p to divide n at (0, ell) and force ell^2 to divide its multiplier.
    order = r*ell**2
    p = 1+312*order
    base = pow(2, 312, p)
    assert fmpz(p).is_prime() and pow(base, order, p) == 1
    assert all(pow(base, order//f, p) != 1 for f in (r, ell))
    target = (-pow(int(q % p), -1, p)-ell*int(wheel % p)) % p
    multiple = fmpz.primorial_ui(10_000)*ell**2
    c = int(multiple)*(target*pow(int(multiple % p), -1, p) % p)
    assert c.bit_length() == 14_844
    n = 1+q*(c+wheel*ell)
    assert n % p == 0 and n > p and n.bit_length() > N
    if check_wheel:
        assert (1+q*c).gcd(wheel) == 1
        print("Whole first row cleared the full primorial")
    grid = layout(wheel, v, v*c, range(ROWS), T)
    assert grid.rows[0] == (0, 0) and ROWS < ell <= T < 2*ell
    assert all((grid.z+t) % ell for t, _ in grid.rows[1:])
    assert not collision(grid, wheel, r)
    # The known order permits reducing exponents only in this control.
    power = int((q//r) % order)
    assert gcd(power*v, order) == 1
    unit = pow(fmpz(base), power, p)
    start = pow(unit, grid.z % order, p)
    jump = pow(unit, int(wheel % order), p)
    started = process_time()
    top, bottom, scale = products(grid, r, unit, start, jump, fmpz(p))
    elapsed = process_time()-started
    assert scale != 0 and top == 0 and bottom != 0
    started = process_time()
    literal_top, literal_bottom, _ = products(grid, r, unit, start, jump, fmpz(p), direct=True)
    direct_time = process_time()-started
    assert top == literal_top*scale % p and bottom == literal_bottom*scale % p
    # The same column is outside a shorter rectangle.
    cropped = Grid(v, grid.z, ell-1, grid.rows)
    assert projected(cropped, r, unit, start, jump, fmpz(p)) == 1
    print("Compressed challenge positions, candidate and divisor bits, projected and direct CPU seconds",
          ROWS*T, n.bit_length(), p.bit_length(), elapsed, direct_time)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start_time = process_time()
    example()
    nonunits()
    small_rings()
    specialization()
    reduced()
    benchmark()
    bounds()
    full_control("--check-wheel" in sys.argv)
    print("CPU seconds", process_time()-start_time)
