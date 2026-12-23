"""Linear and cubic prime counts from short divisibility windows."""
from math import lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, exponents
from grid_parallel_sqreplicate import survivor_flags

WIDTH = 16
RAW = 2**36
OUTPUT = 2**24
NORMAL = (1-WIDTH)*(1-WIDTH**2)
FROZEN = 6_805_915
WINDOWS = (5, 7, 9, 11, 13, 16, 17)
EXTENDED = WINDOWS+(19,)
PREFIX = {
    WINDOWS: (109874883670273, 125202148671600, 124676049738240),
    EXTENDED: (18724430625852673, 10935531770763600, 53708990621045760),
}


def coefficients(widths):
    """CRT weights giving M on primes and zero on composites, modulo M squared."""
    m = prod(widths)
    weights = {}
    for w in widths:
        complement = m//w
        weights[w] = complement**2*pow(complement, -1, w*w) % (m*m)
        for v in widths:
            assert weights[w] % (v*v) == (complement if v == w else 0) % (v*v)
    assert sum(w*c for w, c in weights.items()) % (m*m) == m
    return weights


def join(residues, widths):
    """Combine one ordinary residue per squared width."""
    m = prod(widths)
    return sum(residues[w]*(m//w)**2*pow((m//w)**2, -1, w*w) for w in widths) % (m*m)


def prefix(positions):
    """Compute the actual product and two weighted prefix sums modulo M²."""
    totals = {w: np.zeros(w*w, dtype=np.int64) for w in EXTENDED}
    plain, addresses = dict.fromkeys(EXTENDED, 0), dict.fromkeys(EXTENDED, 0)
    tables = {}
    for w in EXTENDED:
        if w in (9, 16):
            continue
        period = w*(w-1)
        two = np.array([pow(16, i, w*w) for i in range(period)])
        three = np.array([pow(81, i, w*w) for i in range(period)])
        tables[w] = (1+36*three[:, None]*two[None, :]) % (w*w)
    for start in range(0, len(positions), 131072):
        r = positions[start:start+131072].astype(np.int64)
        # Exact high half of the 64-by-26 bit multiplication, in 32-bit limbs.
        floors = []
        for slope in (LOWER, LOWER+1):
            high, low = divmod(slope, 2**32)
            floors.append((high*r+((low*r) >> 32)) >> 32)
        assert np.array_equal(*floors)
        v = HEIGHT-r-2*floors[0]
        assert np.all(4*v+2 >= 74) and np.all(4*r+2 >= 38)
        for w in EXTENDED:
            if w in (9, 16):
                residues = np.ones_like(r)
            else:
                period = len(tables[w])
                residues = tables[w][r % period, v % period]
            assert np.all(residues % {16: 2, 9: 3}.get(w, w))
            totals[w] += np.bincount(residues, minlength=w*w)
            plain[w] += int(residues.sum())
            addresses[w] += int((r*residues).sum())
    products = {}
    for w, hist in totals.items():
        assert int(hist.sum()) == FROZEN
        value = 1
        for residue, count in enumerate(hist):
            value = value*pow(residue, int(count), w*w) % (w*w)
        products[w] = value
    for widths in (WINDOWS, EXTENDED):
        m = prod(widths)
        p = join(products, widths)
        inverse = pow(p, -1, m*m)
        constant = join(plain, widths)
        weighted = join(addresses, widths)
        assert (p, m*(constant % m), m*(weighted % m)) == PREFIX[widths]
        print("Widths, M, M², P, inverse, two raw prefix sums", widths, m, m*m,
              p, inverse, m*(constant % m), m*(weighted % m))
    wide = 2**26
    print("Wide raw prefix sums", wide*len(positions), wide*(int(positions.sum()) % wide))


def direct_windows():
    populations = {}
    for n in (2917, 746497, 3779137, 23*29*31, 23**2*37, 23*29*31*37):
        counts = dict.fromkeys(EXTENDED, 0)
        for lo in range(0, n, 65_536):
            x = np.arange(lo, min(lo+65536, n), dtype=np.int64)
            running = np.ones_like(x)
            for j in range(max(EXTENDED)):
                running *= x-j
                running %= n
                if j+1 in counts:
                    counts[j+1] += int(np.count_nonzero(running == 0))
        omega = len(fmpz(n).factor())
        assert all(total == w**omega for w, total in counts.items())
        populations[n] = counts
    common = prod(populations)
    for widths in (WINDOWS, EXTENDED):
        weights = coefficients(widths)
        m = prod(widths)
        for how_many in range(1, len(populations)+1):
            chosen = list(populations.items())[:how_many]
            for use_address in (False, True):
                total = expected = 0
                for j, (n, counts) in enumerate(chosen, 1):
                    scale = j if use_address else 1
                    total += scale*n*sum(c*counts[w]*(common//n) for w, c in weights.items())
                    expected += scale*int(fmpz(n).is_prime())
                assert total*pow(common, -1, m*m) % (m*m) == m*expected
    print("Direct nested-window controls, counts or address sums", len(populations)*len(EXTENDED), 24)


def prefix_limits():
    for w in (17, 19):
        boundary = 100_000_000/arb(w)+(arb(w).log()-1)/arb(10).log()
        print("Certified zero-window endpoint log10 below", w, float(boundary))
    k, end = 2**26, 4_059_000_000
    assert LAST < k < 70_000_000 and k*k < 2**74
    maximum = sum(k*(arb(end)/h).log()/(2*h*(arb(k)/(12*h)).log())
                  for h in range(1, end//70_000_000+1))
    assert maximum < 99_999_316*arb(10).log()
    print("Wide window, checked endpoint, log10 bound", k, end, float(maximum/arb(10).log()))


def raw_term(population):
    return population*(population-WIDTH**2)*(population-WIDTH**3) % RAW


def answer(total):
    assert total % WIDTH**3 == 0
    return (total//WIDTH**3)*pow(NORMAL, -1, OUTPUT) % OUTPUT


def root_mask(n):
    """All x with N dividing a product of sixteen consecutive integers."""
    assert n < 2**31
    flags = np.empty(n, dtype=np.uint8)
    for lo in range(0, n, 65_536):
        x = np.arange(lo, min(lo+65_536, n), dtype=np.int64)
        product = x.copy()
        for j in range(1, WIDTH):
            product *= x-j
            product %= n
        flags[lo:lo+len(x)] = product == 0
    return flags


def direct():
    # Include a repeated factor and populations beyond the two exact zeros.
    examples = (2917, 746497, 3779137, 17*19, 17**2*19, 17*19*23,
                17*19*23*29, 17*19*23*29*31)
    for n in examples:
        start = process_time()
        positions = np.flatnonzero(root_mask(n))
        elapsed = process_time()-start
        factors = fmpz(n).factor()
        assert min(p for p, e in factors) > WIDTH
        count = len(positions)
        assert count == WIDTH**len(factors)
        assert answer(raw_term(count)) == int(fmpz(n).is_prime())
        first = int(positions[WIDTH]) if count > WIDTH else None
        print("Direct N, population, first extra, CPU seconds", n, count, first, round(elapsed, 5))


def small_labels():
    checked = primes = rows = largest = 0
    for height in range(7, 36, 2):
        halves_by_base = halves(height)
        values = {}
        for label in halves_by_base[2]+halves_by_base[3]:
            n = int(label.n)
            factors = fmpz(n).factor()
            if any(p <= WIDTH for p, e in factors):
                continue
            assert prod(int(p)**e for p, e in factors) == n
            population = WIDTH**len(factors)
            assert answer(raw_term(population)) == int(label.n.is_prime())
            for widths in (WINDOWS, EXTENDED):
                m = prod(widths)
                term = sum(c*w**len(factors) for w, c in coefficients(widths).items())
                assert term % (m*m) == m*int(label.n.is_prime())
            values[n] = population
            largest = max(largest, len(factors))
        if values:
            expected = sum(int(fmpz(n).is_prime()) for n in values)
            assert answer(sum(map(raw_term, values.values())) % RAW) == expected
            checked += len(values)
            primes += expected
            rows += 1
    print("Reduced rows, positions, primes, largest support", rows, checked, primes, largest)


def binary_rank(matrix):
    """Bit-packed elimination over F2, independent of the polynomial gcd."""
    pivots = {}
    for row in np.packbits(matrix, axis=1):
        bits = int.from_bytes(row, "little")
        while bits:
            i = bits.bit_length()
            if i not in pivots:
                pivots[i] = bits
                break
            bits ^= pivots[i]
    return len(pivots)


def channel(labels, centered):
    period = lcm(*labels)
    full = prod(labels)
    masks = {}
    total = 0
    for n in labels:
        mask = root_mask(n)
        repeated = np.tile(mask, period//n)
        # At reduced size the number of repeats can differ from one modulo 2^36.
        summed = int(repeated.sum())*(full//period)
        adjusted = summed*pow(full//n, -1, RAW) % RAW
        assert adjusted == int(mask.sum())
        total += raw_term(adjusted)
        if centered:
            mask[:WIDTH] ^= 1
        masks[n] = mask
    assert answer(total % RAW) == sum(int(fmpz(n).is_prime()) for n in labels)
    word = np.zeros(period, dtype=np.uint8)
    for n, mask in masks.items():
        word ^= np.tile(mask, period//n)
    polynomial = nmod_poly(word.tolist(), 2)
    x = nmod_poly([0, 1], 2)
    support = period-polynomial.gcd(x**period-1).degree()
    stride = 1 << (sum(labels)-1).bit_length()
    assert stride*support <= full
    grid = np.arange(support)
    positions = grid[:, None]*stride+grid
    assert binary_rank(word[positions % period]) == support
    print("Centered, labels, common period, finite cut rank", centered, labels, period, support)


def scale():
    flags = survivor_flags()
    assert int(flags.sum()) == FROZEN < OUTPUT
    assert lcm(*range(1, 17)) < FROZEN < prod(WINDOWS)
    assert lcm(*range(1, 19)) < LAST < prod(EXTENDED)
    last = len(flags)-int(np.argmax(flags[::-1]))
    assert 4*exponents(last)[0]+2 >= 74
    prefix((np.flatnonzero(flags)+1).astype(np.int32))
    prefix_limits()
    bound = 332_192_826*arb(2).log()/arb(70_000_000).log()
    assert 12_746_813 < bound < 12_746_814
    for deficit in (12_746_813, WIDTH-1):
        fraction = 1-arb(deficit+FROZEN-1)/70_000_000
        print("Per-label spectral deficit numerator, batch rank fraction above",
              deficit, float(fraction))
    assert 332_192_817*arb(2).log() > 100_000_000*arb(10).log()
    print("Inverse normalization", pow(NORMAL, -1, OUTPUT))
    for bits, degree in ((26, 1), (23, 1), (8, 2), (4, 3), (3, 4), (1, 7)):
        base = 2**bits
        precision = bits*degree*(degree+1)//2
        modulus = 2**precision
        assert FROZEN < modulus and base < 70_000_000
        denominator = prod(1-base**j for j in range(1, degree))
        for omega in range(1, 32):
            z = base**(omega-1)
            value = z*prod(z-base**j for j in range(1, degree))
            assert value*pow(denominator, -1, modulus) % modulus == int(omega == 1)
        print("Window, polynomial degree, count precision", base, degree, precision)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    scale()
    direct_windows()
    direct()
    small_labels()
    for selected in ((17*19, 17*23, 19*23), (17*19, 17*23, 19*23, 29)):
        for subtract in (False, True):
            channel(selected, subtract)
    print("CPU seconds", round(process_time()-start, 4))
