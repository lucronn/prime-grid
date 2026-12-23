"""Check a shared base-three grid and a small readout of its prime product."""
from collections import Counter
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from grid_radial_chirp import geometric_blocks, triangle, unscale
from grid_radial_order_tree import powers
from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_sphere_bandrotate import B, CUTOFF, R, band, candidate, certify
from grid_sphere_bandtransfer import split_counts
from grid_sphere_orbitsigns import remaining_labels


def layout(r, b, labels, base, step, last, q, field):
    """Solve for one starting index per column and a shared downward step."""
    modulus = q*q*field
    project = q*q*pow(q*q, -1, field)
    width = len(labels)
    power = pow(2, r, modulus)
    scale = (power << (2*b+6)) % modulus
    delta = scale*(step % modulus) % modulus
    inverse = pow(delta, -1, modulus)
    step_y = -width*project*inverse % modulus
    assert step_y and delta*step_y % (q*q) == 0 and (delta*step_y+width) % field == 0
    constant = (1+scale*(base % modulus)) % modulus
    starts = []
    for x, j in enumerate(labels):
        before = constant+power*power*((2 << (2*b))-j*j)-2*power*j
        target = 1+q+project*(last-x-1-q)
        index = (target-before)*inverse % modulus
        result = before+index*delta
        assert result % (q*q) == 1+q and result % field == last-x
        starts.append(index)
    return starts, step_y


def coefficients(b, labels, starts, step_y, shared, modulus):
    """Supply the top row of powers and the common geometric ratio."""
    x, y, u, z = shared
    terms = []
    for j, index in zip(labels, starts, strict=True):
        assert j < 0
        term = pow(y, (2 << (2*b))-j*j, modulus)*pow(x, -j, modulus) % modulus
        terms.append(term*u*pow(z, index, modulus) % modulus)
    return terms, pow(z, step_y, modulus)


def locate(value, q, field, last):
    """Read a count and, if there is no wraparound, the prime pixel labels."""
    count, remainder = divmod(value % (q*q)-1, q)
    assert remainder == 0 and 0 <= count < q
    if count*last.bit_length() >= field.bit_length():
        return count, None
    factors = fmpz(value % field).factor()
    addresses = sorted(int(p) for p, multiplicity in factors for _ in range(multiplicity))
    assert len(addresses) == len(set(addresses)) == count
    assert all(2 <= a <= last for a in addresses)
    return count, addresses


def reduced():
    r, b, cutoff = 85, 4, 11
    last, rows, q, field = 13, 3, 13, 65537
    labels = [-21, -15, -13, -9, -7]
    base, step = band(r, b, cutoff)
    starts, step_y = layout(r, b, labels, base, step, last, q, field)
    mask = {a for a in range(2, last+1) if fmpz(a).is_prime()}
    tag = q*q*field
    period = lcm(q*(q-1), field-1)
    histogram = Counter()
    raw = set()
    examples = {}
    shared_factors = 0
    for run in range(101):
        # Keep both inputs to the gcd identical modulo the readout modulus.
        offsets = [k+run*tag*period for k in starts]
        grid = {}
        for t in range(rows):
            for i, (j, k) in enumerate(zip(labels, offsets, strict=True)):
                a = last-i-t*len(labels)
                c = base+step*(k+step_y*t)
                n = candidate(r, b, j, c)
                assert gcd(n, step) == 1 and n % (q*q) == 1+q and n % field == a % field
                assert certify(r, b, j, c) == bool(fmpz(n).is_prime())
                grid[a] = n
        selected = [grid[a] for a in mask]
        modulus = prod(selected)
        shared_factors += lcm(*selected) != modulus
        expected = sorted(a for a in mask if fmpz(grid[a]).is_prime())
        shift = r+2*b+5
        exponents = [1 << r, 1 << (2*r-1), base << shift, step << shift]
        shared = powers(3, exponents, modulus, 8)
        assert shared == [pow(3, e, modulus) for e in exponents]
        terms, ratio = coefficients(b, labels, offsets, step_y, shared, modulus)
        blocks, scale = geometric_blocks(terms, ratio, modulus, rows, check_points=True)
        direct = prod(1+pow(3, n//2, modulus) for n in grid.values()) % modulus
        assert unscale(blocks, scale, modulus) == direct
        result = gcd(modulus, prod(blocks))
        assert result == prod(grid[a] for a in expected)
        count, decoded = locate(result % tag, q, field, last)
        assert decoded == expected
        histogram[count] += 1
        unscaled = prod(1+pow(3, n//2, tag) for n in grid.values()) % tag
        raw.add((modulus % tag, unscaled))
        examples.setdefault(count, (run, decoded, result % tag))
    assert raw == {(5_797_286, 950_286)} and shared_factors > 0
    assert examples == {0: (0, [], 1), 1: (11, [7], 8_847_502), 2: (100, [3, 7], 10_748_089)}
    print("Reduced grids by hit count, grids with shared divisors", dict(histogram), shared_factors)
    print("Raw inputs mod tag, first (run, locations, gcd mod tag) for each count", raw, examples)


def check_divisors(labels, starts, step_y, base, step):
    """Solve one linear congruence per column, then check the actual integers."""
    primes = [2*h+1 for h in range(CUTOFF+1, 110_006_214, 2)
              if fmpz(h).is_prime() and fmpz(2*h+1).is_prime()]
    assert len(primes) == 27 and all(pixels(primes).values())
    product = prod(primes)
    c, d = base % product, step % product
    hits = {}
    for p in primes:
        power = pow(2, R, p)
        scale = pow(2, R+2*B+6, p)
        delta = scale*(d % p) % p
        inverse = pow(step_y*delta, -1, p)
        constant = (1+scale*(c % p)+power*power*(2 << (2*B))) % p
        for x, (j, k) in enumerate(zip(labels, starts, strict=True)):
            top = constant-(power*j)**2-2*power*j+delta*(k % p)
            y = -top*inverse % p
            address = LAST-x-WIDTH*y
            if address >= 2 and fmpz(address).is_prime():
                hits[address] = p
    assert hits == {382611511: 220004507, 9662329: 220004579,
                    221323211: 220012427, 532889209: 220012427}
    assert all(pixels(hits).values())
    for address, p in hits.items():
        y, x = divmod(LAST-address, WIDTH)
        coefficient = base+step*(starts[x]+step_y*y)
        n = candidate(R, B, labels[x], coefficient)
        assert n.bit_length() >= 332_192_811 and n % p == 0
        print("Prime pixel, x, y, j, candidate bits, verified divisor",
              address, x, y, labels[x], n.bit_length(), p)
        del n
    return primes[-1]


def full_control():
    q, field = 110_000_017, (1 << 521)-1
    rows = WIDTH//2+1
    assert LAST == (WIDTH*WIDTH+1)//2
    assert all(fmpz(p).is_prime() for p in (q, field))
    total = sum(split_counts(LAST)[LAST])+1
    assert total == 28_191_098 < q
    labels = next(list(map(int, js[:WIDTH])) for residue, js in remaining_labels() if residue == 3)
    assert len(set(labels)) == WIDTH and all(j < 0 and j % 12 == 3 for j in labels)
    base, step = band(R, B, CUTOFF)
    starts, step_y = layout(R, B, labels, base, step, LAST, q, field)
    index_bits = (max(starts)+(rows-1)*step_y).bit_length()
    assert index_bits <= R-2*B-7-step.bit_length()
    print("Selected addresses, largest index bits", total, index_bits)
    prime = check_divisors(labels, starts, step_y, base, step)

    # Test the readout separately with prime addresses near the far corner.
    near = [a for a in range(LAST, LAST-1000, -1) if fmpz(a).is_prime()][:18]
    assert len(near) == 18 and all(pixels([q, *near]).values())
    projection = q*q*pow(q*q, -1, field)
    tag = q*q*field
    value = 1
    for count in range(19):
        found, decoded = locate(value, q, field, LAST)
        assert found == count and decoded == (sorted(near[:count]) if count <= 17 else None)
        if count < 18:
            value = value*(1+q+projection*(near[count]-1-q)) % tag

    # Only the known control prime permits this exponent reduction.
    period = prime-1
    shift = R+2*B+5
    low = pow(2, R, period)
    high = pow(2, 2*R-1, period)
    half = pow(2, R-1, period)
    scale = pow(2, shift, period)
    c, d = base % period, step % period
    shared = [pow(3, e, prime) for e in (low, high, scale*c % period, scale*d % period)]
    terms, ratio = coefficients(B, labels, starts, step_y, shared, prime)
    assert ratio != 1 and pow(ratio, period//2, prime) == 1
    start = process_time()
    blocks, scale_factor = geometric_blocks(terms, ratio, prime, rows, check_points=True)
    elapsed = process_time()-start
    for t in (0, rows//2, rows-1):
        direct = 1
        for j, k in zip(labels, starts, strict=True):
            coefficient = (c+d*(k+step_y*t)) % period
            h = half*((2 << (2*B))-j*j)+(coefficient << (2*B+5))-j
            direct = direct*(1+pow(3, h*low % period, prime)) % prime
        assert blocks[t] == direct*pow(ratio, triangle(WIDTH+1)-triangle(t), prime) % prime
    result = unscale(blocks, scale_factor, prime)
    assert result != 0
    print("Addresses, control prime, ratio, result, convolution + cross-check CPU seconds",
          WIDTH*rows, prime, ratio, result, round(elapsed, 4))

    # Count actual nonzero bytes without ever forming prize-sized modular residues.
    def byte_cost(n, offset):
        digits = (n << (offset % 8)).to_bytes((n.bit_length()+offset % 8+7)//8, "little")
        return len(digits)-digits.count(0)+max(digits)-2

    squares = 8*((2*R-1)//8)
    extra = sum(byte_cost(n, offset) for n, offset in
                ((1, R), (1, 2*R-1), (base, shift), (step, shift)))
    assert (2 << (2*B))-max(j*j for j in labels) > 1 << 26
    size = (total*(2*R+26)+7)//8
    print("Shared squares, bucket products, bytes per dense residue, T4 write years for squares",
          squares, extra, size, size*squares/320e9/31557600)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    reduced()
    full_control()
