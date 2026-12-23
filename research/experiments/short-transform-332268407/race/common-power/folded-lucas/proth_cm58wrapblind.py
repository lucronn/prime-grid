"""Construct a split-prime product before looking up any factors of the input list."""

from hashlib import sha256
from math import gcd, isqrt, prod
from statistics import median
from sys import argv
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_cm58wrapjump import FIRST, M, SIZE, WIDTH, product_and_hits
from proth_eta_strassen import interval
from proth_shared import root_product

BASE = -58
START = SIZE+(1 << 15)+1
COUNT = 256
N = 12_824_673
MASK_HASH = "d2f331ac42c74264052fa319e0d65489bde17a43f29f8a2425a11678578b47f3"


def saturate(value, multiple):
    """Remove all copies of primes in the given multiple."""
    shared = gcd(value, multiple)
    while shared > 1:
        value //= shared
        shared = gcd(value, shared)
    return value


def matrix(first, factor, low, high):
    """Return numerator, denominator and scaled prefix sum of this segment."""
    if high-low == 1:
        denominator = fmpz(2*(low+1))
        return fmpz(factor)*(first+2*low), denominator, denominator
    mid = (low+high)//2
    left, lower, prefix = matrix(first, factor, low, mid)
    right, upper, suffix = matrix(first, factor, mid, high)
    return left*right, lower*upper, prefix*upper+left*suffix


def packet_screen(first, count):
    """Return a multiple of every eligible prime, including when some r_j are powers."""
    assert first % 2 == 1 and first > max(29, count) and count > 0
    numerator, denominator, series = matrix(first, 1-BASE, 0, count)
    packet = numerator//fmpz(1-BASE)**count
    residue = pow(fmpz(BASE), (first-1)//2, packet)*series-denominator
    screened = packet.gcd(residue)
    if screened == 1:
        return 1
    small = denominator if count >= 29 else fmpz.fac_ui(29)
    limit = (first+2*(count-1)).bit_length()+1
    purge = pow(small, limit, screened)
    return int(screened//screened.gcd(purge))


def short_order(modulus, base, limit):
    """Collect all factors whose order divides any exponent in 1..limit."""
    if modulus == 1 or limit < 1:
        return 1
    low = limit//2
    length = limit-low
    width = isqrt(length-1)+1
    babies = [1]
    for _ in range(1, width):
        babies.append(babies[-1]*base % modulus)
    polynomial = root_product(fmpz_mod_poly_ctx(modulus), babies)
    step = babies[-1]*base % modulus
    giants = []
    giant = pow(base, low, modulus)
    for _ in range(length//width):
        giant = giant*step % modulus
        giants.append(giant)
    acc = 1
    for value in polynomial.multipoint_evaluate(giants):
        acc = acc*int(value) % modulus
    for _ in range(length % width):
        giant = giant*base % modulus
        acc = acc*(giant-1) % modulus
    return gcd(acc, modulus)


def certify(first, count, screened):
    last = first+2*(count-1)
    assert last < first*first
    upper = isqrt(last)
    stripped = screened
    if screened > 1 and upper > max(29, count):
        small, _ = interval(0, upper, screened)
        stripped = saturate(screened, small)
    # Any remaining false hit r=kp has order dividing k-1, an even number.
    max_cofactor = last//(max(29, count, upper)+1)
    suspect = short_order(stripped, BASE**2, (max_cofactor-1)//2)
    uncertain = suspect
    if suspect > 1:
        # A composite r=kp cannot satisfy a^r=a for all a=1..max_cofactor < p.
        for base in range(2, max_cofactor+1):
            _, denominator, series = matrix(first, 1-base**2, 0, count)
            residue = pow(base, first-1, uncertain)*series-denominator
            uncertain = gcd(uncertain, int(residue))
            if uncertain == 1:
                break
    return stripped//suspect*uncertain, stripped, suspect


def search(first, count):
    start = process_time()
    screened = packet_screen(first, count)
    filtered = process_time()
    modulus, stripped, suspect = certify(first, count, screened)
    found = process_time()
    if modulus > 1:
        residue, hits, marked, fallback = product_and_hits(modulus, SIZE, WIDTH)
    else:
        residue, hits, marked, fallback = 0, {}, 0, 0
    done = process_time()
    for i, g in hits.items():
        assert 1 < g <= modulus and modulus.bit_length() < M
        assert (1+29*(FIRST+6*i)**2*pow(2, M, g)) % g == 0
    print("Interval, screen, stripped, suspect, exact bits, marked, fallback", first, first+2*(count-1),
          screened.bit_length(), stripped.bit_length(), suspect, modulus.bit_length(), marked, fallback)
    print("Product residue", residue)
    print("Found before reference scan", sorted(hits.items()))
    print("Filter, certify, lookup, total CPU", filtered-start, found-filtered, done-found, done-start, flush=True)
    return modulus, hits


def reference(first, count):
    from proth_cm58lowpart import alternate

    result = {}
    product = 1
    for p in range(first, first+2*count, 2):
        if fmpz(p).is_prime() and fmpz(BASE).jacobi(p) == 1:
            product *= p
            for i in alternate(p):
                result[i] = result.get(i, 1)*p
    return product, result


def controls():
    cases = extras = ambiguous = repaired = retained = 0
    for first in (31, 61, 101, 197, 503, 1013, 2027, 4013, 8011, 16001, 32003, 64001):
        for count in (1, 2, 7, 16, 29, 53, 101):
            if first <= count:
                continue
            for offset in range(0, 50, 2):
                low = first+offset
                screened = packet_screen(low, count)
                exact, stripped, suspect = certify(low, count, screened)
                target = prod(p for p in range(low, low+2*count, 2)
                              if fmpz(p).is_prime() and fmpz(BASE).jacobi(p) == 1)
                assert screened % target == 0 and exact == target
                cases += 1
                extras += screened != target
                ambiguous += suspect > 1
                repaired += stripped != target
                retained += gcd(target, suspect) > 1
    print("Small cases, overcoverage, ambiguous, repairs, retained", cases, extras, ambiguous, repaired, retained)
    for modulus in (31*41, 37*43*151, 101*103*107*109):
        for limit in range(200):
            direct = prod((pow(BASE, 2*j, modulus)-1) for j in range(1, limit+1))
            assert short_order(modulus, BASE**2, limit) == gcd(modulus, direct)


def larger():
    for bits in (27, 36, 50, 80, 127):
        first = (1 << bits)+1
        count = 512
        start = process_time()
        screened = packet_screen(first, count)
        done = process_time()
        eligible = [p for p in range(first, first+2*count, 2)
                    if fmpz(p).is_prime() and fmpz(BASE).jacobi(p) == 1]
        target = prod(eligible)
        assert screened % target == 0
        print("Depth, eligible primes, extra factor, screen CPU, reference CPU", bits, len(eligible),
              screened//target, done-start, process_time()-done)


def verify():
    packet, hits = search(START, COUNT)
    timings = []
    for _ in range(9):
        start = process_time()
        check = reference(START, COUNT)
        timings.append(process_time()-start)
        assert check == (packet, hits)
    print("Reference median CPU", median(timings))
    return hits


def extend(live, hits):
    from proth_cm58wrapjump import MASK_HASH as prior_hash, N as prior_n

    assert sha256(live).hexdigest() == prior_hash
    fresh = {i: g for i, g in hits.items() if live[i]}
    for i, g in fresh.items():
        assert (1+58*(FIRST+6*i)**2*pow(4, (M-1)//2, g)) % g == 0
        live[i] = 0
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == prior_n-len(fresh) == N and digest == MASK_HASH
    print("Fresh, remaining, excluded, SHA-256", fresh, remaining, SIZE-remaining, digest)
    return live


def mask():
    from proth_cm58wrapjump import mask as prior

    return extend(prior(), verify())


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    hits = verify()
    controls()
    larger()
    print("CPU before mask", process_time()-start_time, flush=True)
    if "--mask" in argv:
        from proth_cm58wrapjump import mask as prior

        extend(prior(), hits)
    print("Total CPU", process_time()-start_time)
