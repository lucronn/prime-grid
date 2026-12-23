"""Exact inversion-free P−1 wheel blocks, small composites and archived projections."""

from hashlib import sha256
import json
from math import ceil, gcd, isqrt, lcm, log, log1p, prod
from pathlib import Path
import sys

from flint import fmpz, fmpz_poly

from orbit_product import ARCHIVE, RACE, archive

sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from rank_public_effort import pm1_model

HERE = Path(__file__).resolve().parent
B1 = 2_500_000
REFERENCE = 1_201_276_440
EXTENDED = 2_400_000_000
D = 210
OFFSETS = tuple(b for b in range(-D//2, D//2) if gcd(b, D) == 1)
M = len(OFFSETS)
LENGTH = 128
OUTPUTS = LENGTH - M


def triangular(j):
    return j*(j-1)//2


def kernel(x, modulus):
    """A reversed polynomial kernel for cyclic convolution."""
    y = pow(x, D, modulus)
    poly = [1]
    for b in OFFSETS:
        root = pow(x, D+b, modulus)
        # Multiply by z-root, updating from high to low degree.
        poly.append(0)
        for i in range(len(poly)-1, 0, -1):
            poly[i] = (poly[i-1] - root*poly[i]) % modulus
        poly[0] = -root*poly[0] % modulus
    reverse = [0]*LENGTH
    for i, coefficient in enumerate(poly):
        scale = pow(y, triangular(M)-triangular(i), modulus)
        reverse[-i % LENGTH] = coefficient*scale % modulus
    return fmpz_poly(reverse)


def block(x, modulus, reverse, start):
    """Return OUTPUTS scaled products for centers (start+j)*D."""
    if start < 1 or modulus < 2:
        raise ValueError("positive center indices and modulus >= 2 required")
    y = pow(x, D, modulus)
    n = start+1
    power = pow(y, triangular(n), modulus)
    ratio = pow(y, n, modulus)
    inputs = []
    for i in range(LENGTH):
        inputs.append(power)
        power = power*ratio % modulus
        ratio = ratio*y % modulus
    # Exact integer convolution, folded modulo z^LENGTH - 1.
    result = reverse*fmpz_poly(inputs)
    return [int((result[j] + result[j+LENGTH]) % modulus) for j in range(OUTPUTS)]


def checked_block(x, modulus, start):
    reverse = kernel(x, modulus)
    values = block(x, modulus, reverse, start)
    for k, actual in enumerate(values, start):
        literal = prod(pow(x, k*D+b, modulus)-1 for b in OFFSETS)
        exponent = D*(triangular(M)+triangular(k+1)+M)
        assert actual == literal*pow(x, exponent, modulus) % modulus
        if gcd(x, modulus) == 1:
            assert gcd(actual, modulus) == gcd(literal, modulus)
    return values


def lcm_to(bound):
    """Build the maximal prime powers and combine with a balanced product."""
    sieve = bytearray([1]) * (bound+1)
    for p in range(2, isqrt(bound)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((bound-p*p)//p+1)
    powers = []
    for p in range(2, bound+1):
        if sieve[p]:
            power = p
            while power*p <= bound:
                power *= p
            powers.append(power)
    while len(powers) > 1:
        powers = [prod(powers[i:i+32], start=fmpz(1)) for i in range(0, len(powers), 32)]
    return int(powers[0])


def small_controls():
    for bound in (2, 7, 13, 64, 101, 1000):
        assert lcm_to(bound) == lcm(*range(1, bound+1))
    # One complete two-block calculation without supplying any divisors.
    p = 41
    n = 2**p-1
    x = pow(3, 2*p*lcm_to(7), n)
    assert gcd(x-1, n) == 1
    first = checked_block(x, n, 1)
    second = checked_block(x, n, 1+OUTPUTS)
    assert first[-1] == block(x, n, kernel(x, n), OUTPUTS)[0]
    factor = gcd(prod(first + second), n)
    assert factor == 13367 and gcd(first[0], n) == factor
    other = [(15, 2), (35, 3), (49, 6), (121, 7), (2**31*11, 13), (45, 3)]
    for index, (modulus, base) in enumerate(other):
        checked_block(base, modulus, 1+index*OUTPUTS)
    return dict(p=p, b1=7, factor=factor, blocks=2+len(other),
                outputs=(2+len(other))*OUTPUTS)


def center(r):
    return (r+D//2)//D


def archive_controls():
    pairs = archive()
    source = json.loads((HERE/"orbit_product.json").read_bytes())["archive"]
    assert sha256(json.dumps(pairs).encode()).hexdigest() == source["sha256"]
    powers = lcm_to(B1)
    rows = []
    for p, q in pairs:
        if q <= 2**84:
            continue
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and pow(2, p, q) == 1
        k, rem = divmod(q-1, 2*p)
        assert rem == 0
        # 2p*LCM mod (q-1) = 2p*(LCM mod k).
        x = pow(3, 2*p*(powers % k), q)
        r = k//gcd(k, powers)
        assert pow(x, r, q) == 1
        row = dict(p=p, q=q, order=r)
        if r == 1:
            assert x == 1
        else:
            # These assertions prove the exact order on this archive.
            assert x != 1 and fmpz(r).is_prime() and B1 < r <= EXTENDED
            c = center(r)
            start = center(B1+1) + ((c-center(B1+1))//OUTPUTS)*OUTPUTS
            offset = r-c*D
            assert offset in OFFSETS
            values = checked_block(x, q, start)
            assert values[c-start] == 0
            assert all(v != 0 for i, v in enumerate(values, start) if i != c)
            row.update(start=start, index=c-start, offset=offset)
        rows.append(row)
    first = sum(row["order"] == 1 for row in rows)
    original = sum(row["order"] <= REFERENCE for row in rows)
    assert (len(rows), first, original) == (53, 19, 50)
    return dict(lcm_bits=powers.bit_length(), stage_one=first,
                reference_stage_two=original-first, extra=len(rows)-original,
                blocks=len(rows)-first, outputs=(len(rows)-first)*OUTPUTS, rows=rows)


def scale():
    ranking = json.loads((RACE/"broad-screen/ranking.json").read_bytes())["leaders"][0]
    p = ranking["p"]
    assert (p, ranking["bits"], ranking["b1"], ranking["b2"]) == (337223773, 84, B1, REFERENCE)
    dated = ARCHIVE/"20261215"
    source = dated/"pm1prob.c"
    prior = json.loads((dated/"effort-ranking.json").read_bytes())
    assert sha256(source.read_bytes()).hexdigest() == prior["pm1_source_sha256"]
    survival = pm1_model(source)
    initial = survival(p, 84, B1, REFERENCE)
    assert abs(initial + ranking["pm1_rejection"] - 1) < 1e-12
    days = json.loads((RACE/"broad-screen/cuda/summary.json").read_bytes())["days"]
    rows = []
    for bound in (REFERENCE, EXTENDED):
        count = center(bound)-center(B1+1)+1
        blocks = (count+OUTPUTS-1)//OUTPUTS
        fraction = survival(p, 84, B1, bound)/initial
        odds = ranking["odds_denominator"]*fraction
        median = ceil(log(.5)/log1p(-1/odds))
        rows.append(dict(b2=bound, centers=count, blocks=blocks,
                         conditional_rejection=round(1-fraction, 10),
                         free_median_tests=median, free_years=round(median*days/365, 3)))
    return dict(wheel=D, degree=M, length=LENGTH, outputs=OUTPUTS,
                packed_vector_bytes=LENGTH*((p+7)//8), rows=rows)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for initial calculation")
    result = dict(small=small_controls(), archive=archive_controls(), scale=scale())
    path = HERE/"chirp.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["small"], result["scale"], {k:v for k, v in result["archive"].items() if k != "rows"})


if __name__ == "__main__":
    main()
