"""One fixed-base Euler stream for a column of screened independent starts."""
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time_ns

from flint import arb, ctx, fmpz
from gmpy2 import invert, mpz, powmod, primorial

from grid_order_new_theta36_axisprefix import N, TWO, W
from grid_order_new_theta36_rowjump import YEAR_BITS
from grid_order_new_theta36_screenyield import prove


WIDTH = 16_350
ROWS = 512


def budget():
    """Only count one dense write per binary square, at 320 GB/s."""
    assert YEAR_BITS == 8*320*10**9*365*86400
    cost = N*(N-2)
    one_year = YEAR_BITS//cost
    assert one_year == 731
    print("Bytes at one column, full grid", *(slots*N//8 for slots in (ROWS, ROWS*WIDTH)))
    print("Full-grid dense years", (arb(ROWS*WIDTH*cost)/YEAR_BITS).str(14))
    print("Complement table bytes, 2 / 4 / 8",
          *(((1 << (g-1))-1)*g*N//8 for g in (2, 4, 8)))
    # A rounded upper bound on C(2^26) from the two-round sampler.
    p = arb("32.09838475883")*(1+TWO**-57)/(N*TWO.log())
    h = WIDTH*p
    assert 0 < h < 1

    def ceiling(count):
        full, partial = divmod(count, WIDTH)
        return 1-(1-h)**full*(1-partial*p)+TWO**-40

    low, high = 0, ROWS*WIDTH
    while low+1 < high:
        mid = (low+high)//2
        if ceiling(mid) < arb("0.5"):
            low = mid
        else:
            high = mid
    assert ceiling(low) < arb("0.5") < ceiling(high)
    print("One-year slots, upper percent, necessary slots and years for 50% in fixed order",
          one_year, (100*ceiling(one_year)).str(14), high,
          (arb(high*cost)/YEAR_BITS).str(14))


def single(labels):
    return [powmod(2, n >> 1, n) for n in labels]


def mask_table(labels):
    """Value for a mask is 2 at selected labels and 1 elsewhere."""
    modulus = prod(labels)
    table = [mpz(1)]
    for n in labels[:-1]:
        other = modulus//n
        basis = other*invert(other, n)
        table += [(entry+basis) % modulus for entry in table]
    return modulus, table


def batch(common, labels, indices):
    try:
        modulus, table = mask_table(labels)
    except ZeroDivisionError:
        return single(labels)
    value = mpz(1)
    all_bits = 2*len(table)-1
    for j in reversed(range(max(indices).bit_length())):
        mask = 0
        for i, exponent in enumerate(indices):
            if exponent.bit_test(j):
                mask |= 1 << i
        value = value*value % modulus
        if mask == all_bits:
            value = (2*value) % modulus
        elif mask:
            multiplier = table[mask] if mask < len(table) else 3-table[all_bits ^ mask]
            value = value*multiplier % modulus
    value = powmod(value, common, modulus)
    return [value % n for n in labels]


def grid(common, columns, size):
    result = []
    for labels, indices in columns:
        if size == 0:
            result.extend(single(labels))
            continue
        for i in range(0, len(labels), size):
            result.extend(batch(common, labels[i:i+size], indices[i:i+size]))
    return result


def reduced(bits, cutoff):
    rng = Random(4_185_600+bits)
    q = (1 << bits)-1
    assert fmpz(q).is_prime()
    common = mpz(W*q)
    step, offset = 4*common, 1+2*common
    target = 1 << (3*bits-20)
    k = int((target+step-1)//step)
    wheel = int(primorial(cutoff)//W)
    stride = wheel*rng.randrange((2*k+wheel-1)//wheel, (3*k+wheel-1)//wheel)
    assert 2*k <= stride < 3*k
    starts = []
    while len(starts) < 16:
        a = rng.randrange(k, 2*k)
        if gcd(offset+step*a, wheel) == 1:
            starts.append(a)

    columns = []
    reference = []
    prime_count = passes = certified = grouped = 0
    for j in (0, 1, 2, 3, 511, 8191, WIDTH-2, WIDTH-1):
        indices = [mpz(1+2*(a+j*stride)) for a in starts]
        labels = [1+2*common*t for t in indices]
        columns.append((labels, indices))
        for n in labels:
            n = int(n)
            assert target < n < q**3 and n % 24 == 13 and gcd(n, wheel) == 1
            value = pow(2, n//2, n)
            reference.append(value)
            prime = bool(fmpz(n).is_prime())
            assert value == n-1 or not prime
            prime_count += prime
            if value == n-1:
                passes += 1
                verified = prove(n, [q], 0, 2)
                assert not verified or prime
                certified += verified
        for start in (0, 8):
            group = labels[start:start+8]
            try:
                modulus, table = mask_table(group)
            except ZeroDivisionError:
                continue
            grouped += 1
            assert modulus == prod(group)
            for mask in range(256):
                entry = table[mask] if mask < 128 else 3-table[255 ^ mask]
                assert all(entry % n == 1+(mask >> i & 1) for i, n in enumerate(group))

    # Size 0 calls GMP directly. Size 1 uses the same digit loop as all batches.
    timings = {size: [] for size in (0, 1, 2, 4, 8)}
    for _ in range(3):
        order = list(timings)
        rng.shuffle(order)
        for size in order:
            before = process_time_ns()
            actual = grid(common, columns, size)
            timings[size].append((process_time_ns()-before)/1e6)
            assert actual == reference
    largest = max(n.bit_length() for labels, _ in columns for n in labels)
    print("Bits, screen, labels, primes, Euler passes, proofs, full batches of 8, CPU ms GMP/1/2/4/8",
          largest, cutoff, len(reference), prime_count, passes, certified, grouped,
          *(round(median(t), 4) for t in timings.values()))
    labels, indices = columns[0]
    assert batch(common, labels[:1]*2, indices[:1]*2) == single(labels[:1]*2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    budget()
    for parameters in ((61, 47), (89, 79), (127, 127)):
        reduced(*parameters)
