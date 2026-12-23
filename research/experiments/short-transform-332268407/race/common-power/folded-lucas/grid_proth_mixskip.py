"""Transfer archived divisors to the Riesel half of the mixed Lucas test."""

from argparse import ArgumentParser
from fractions import Fraction
from gzip import compress, decompress
from hashlib import sha256
from math import gcd, lcm, prod
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import ctx, fmpz
from gmpy2 import is_prime, powmod

from grid_proth_mix import bands, labels
from paired_band import screened_masks
from proth_cm58wraplogarchive import cyclotomic, gfn_tables, mersenne, validate_sources
from proth_eta_band31 import DIGEST, FILE
from sieve import BASE, COUNT, EXPONENT


LIMIT = 1 << 30
OFFSET = (2*BASE + 2)//3
WIDE_REMAINING = 20_581_832
DELTA = Path(__file__).with_suffix(".csv.gz")
BEFORE = "5d6c3028236a6eb0dff69090a5cde8b8739464b074d18fc8e1d42c90cd8c4653"
AFTER = "e9298362fcdaf1c16aba8e52e63ccf4fae81db58859aca97809998bb4e371bb6"
PAIRS = "2a45fdc1573f1850382f389cfbe7a6a0fef2981ff73081d6f95311c1a9bd1f12"


def candidates(mask, positions, q):
    valid = (positions >= 0) & (positions < COUNT)
    i, q = positions[valid], q[valid]
    live = (mask[i//8] >> (i % 8)) & 1
    return [(int(i[j]), int(q[j])) for j in np.flatnonzero(live)]


def proth_pairs(mask):
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    t, q = np.frombuffer(raw, dtype="<u4").reshape(-1, 2).T.astype(np.int64)
    assert q.min() > LIMIT and q.max() < 2*LIMIT and t.max() < 1 << 26
    gap = q - OFFSET - t
    valid = gap % 4 == 0
    pairs = candidates(mask, gap[valid]//4, q[valid])
    for i, prime in pairs:
        pos = prime - OFFSET - 4*i
        assert (1 + (2+3*pos)*pow(2, EXPONENT-1, prime)) % prime == 0
        assert (BASE + 6*i)*2 + (2+3*pos) == 3*prime
    print("Proth archive, aligned rows, live hits", len(t),
          int((valid & (gap >= 0) & (gap < 4*COUNT)).sum()), len(pairs))
    return pairs


def project(mask, primes):
    """Find the unique index i with BASE+6*i equal to 2^(-EXPONENT) modulo q."""
    assert primes.dtype == np.uint64
    pairs = []
    for start in range(0, len(primes), 1 << 14):
        q = primes[start:start+(1 << 14)]
        assert LIMIT < q.min() and q.max() < 1 << 44
        x = np.ones_like(q)
        for bit in bin(EXPONENT)[2:]:
            # Split the square before either unsigned product overflows.
            a, b = x >> 12, x & 4095
            high = (((a*a % q) << 12) + 2*a*b) % q
            x = ((high << 12) + b*b) % q
            if bit == "1":
                x = (x + (x & 1)*q) >> 1
        delta = x.astype(np.int64) - BASE
        modulus = q.astype(np.int64)
        lifts = (-delta*(modulus % 6)) % 6
        positions = (delta + lifts*modulus)//6
        pairs.extend(candidates(mask, positions, modulus))
    return pairs


def transfer(mask):
    start = perf_counter()
    rows = set(proth_pairs(mask))
    print("First cross-sign witnesses", sorted(rows)[:3])
    historical = []
    records = 0
    for source, q in mersenne(minimum=LIMIT):
        records += len(q)
        pairs = project(mask, q)
        if pairs:
            original = dict(zip(q.tolist(), source.tolist()))
            for i, prime in pairs:
                p = original[prime]
                assert fmpz(p).is_prime() and pow(2, p, prime) == 1
                historical.append((i, prime, p))
    print("Mersenne sources, matches, example", records, len(historical), historical[:1])
    historical_set = {(i, q) for i, q, _ in historical}
    print("Shared Proth/Mersenne witnesses", len(rows & historical_set))
    rows.update(historical_set)
    for path, info, order, q in cyclotomic():
        pairs = project(mask, q[q > LIMIT])
        validate_sources(path, info, order, pairs)
        print(path.name, len(pairs), "already present", len(rows.intersection(pairs)), pairs[:2])
        rows.update(pairs)
    q = gfn_tables()
    keller = project(mask, q[q > LIMIT])
    print("Keller", len(keller), keller[:2])
    rows.update(keller)
    for i, prime in rows:
        assert fmpz(prime).is_prime()
        assert LIMIT < prime < 1 << 44
        assert ((BASE+6*i)*pow(2, EXPONENT, prime) - 1) % prime == 0
    print("Transfer seconds after mask reconstruction", round(perf_counter()-start, 4))
    return sorted(rows)


def check_pairs(rows):
    """Verify the compact delta independently without rebuilding the old mask."""
    assert len(rows) == len({i for i, q in rows}) == len({q for i, q in rows}) == 2698
    assert sha256(np.array(rows, dtype="<u8")).hexdigest() == PAIRS
    for i, q in rows:
        assert 0 <= i < COUNT and LIMIT < q < 1 << 44
        assert is_prime(q)
        inverse = int(powmod(2, -EXPONENT, q))
        assert (inverse - BASE)*pow(6, -1, q) % q == i


def read_delta():
    header, *lines = decompress(DELTA.read_bytes()).decode("ascii").splitlines()
    assert header == "index,divisor"
    rows = [tuple(map(int, line.split(","))) for line in lines]
    check_pairs(rows)
    print("Checked saved witnesses", len(rows), "compressed bytes", DELTA.stat().st_size)
    return rows


def riesel_mask(rebuild=False, export=False):
    mask = np.frombuffer(screened_masks()[0], dtype=np.uint8)
    assert sha256(mask).hexdigest() == BEFORE
    if rebuild or export:
        rows = transfer(mask)
        check_pairs(rows)
        if export and not DELTA.exists():
            table = "index,divisor\n" + "".join(f"{i},{q}\n" for i, q in rows)
            with DELTA.open("xb") as out:
                out.write(compress(table.encode("ascii"), mtime=0))
        assert rows == read_delta()
    else:
        rows = read_delta()
    for i, _ in rows:
        assert (int(mask[i//8]) >> (i%8)) & 1
        mask[i//8] &= np.uint8(255 ^ (1 << (i%8)))
    count = int(np.bitwise_count(mask).sum())
    assert count == 10_874_643 - len(rows) == 10_871_945
    assert sha256(mask).hexdigest() == AFTER
    print("Remaining, SHA-256", count, AFTER)
    return mask


def controls():
    # Directly compute all cross gcds of the scaled Riesel survivors against
    # the complete unsieved positive progression, then sieve both lists.
    pairs_seen = cases = 0
    for log_length in (3, 5, 7):
        length = 1 << log_length
        cutoff = 8*length
        k = cutoff+1
        offset = (2*k+2)//3
        primes = [q for q in range(3, 2*cutoff) if fmpz(q).is_prime()]
        for m in (13, 17, 21, 27, 39):
            plus = [(2+3*t)*(1 << m)+1 for t in range(2*length)]
            minus = [(k+6*i)*(2 << m)-1 for i in range(length)]
            left = [n for n in plus if all(n % q for q in primes)]
            right = [n for n in minus if all(n % q for q in primes if q < cutoff)]
            assert prod(left+right) == lcm(*(left+right))
            for i, n in enumerate(minus):
                if n not in right:
                    continue
                for t, value in enumerate(plus):
                    common = gcd(n, value)
                    q = offset+t+4*i
                    assert common == (q if q > cutoff and value % q == 0 else 1)
                    pairs_seen += common > 1
                    cases += 1
    print("Reduced gcd checks, shared divisors", cases, pairs_seen)


def grouped_controls():
    """Lift balanced base-B digits to rational polynomials in the signed multiplier."""
    exact = different = 0
    for m in (17, 29, 47, 79):
        plus, minus = bands(3)
        selected = [row for row in labels(m, plus+minus) if fmpz(row[0]).is_prime()]
        assert selected
        h = prod(n for n, d, sign in selected)
        b = 1 << m
        state = -2*pow(3, -1, h) % h
        previous = []
        for step in range(m-2):
            degree = min(2, len(selected)-1)
            denominator = 3**(1 + step % 4)
            coeff = state * denominator * pow(b, degree, h) % h
            coeff -= h * (coeff > h//2)
            digits = []
            for _ in range(degree):
                coeff, rem = divmod(coeff, b)
                digits.append(rem)
            digits.append(coeff)
            coeffs = [v*(-1)**j for j, v in enumerate(reversed(digits))]
            for n, d, sign in selected:
                value = sum(c*(sign*d)**j for j, c in enumerate(coeffs))
                assert (value - state*denominator) % n == 0
            rational = sum(c*Fraction(-1, b)**j for j, c in enumerate(coeffs))/denominator
            assert (rational.numerator - state*rational.denominator) % h == 0
            height = max(abs(rational.numerator), rational.denominator).bit_length()
            for lag, (initial, bits) in enumerate(reversed(previous[-3:]), 1):
                target = initial
                for _ in range(lag):
                    target = target*target - 2
                discrepancy = target.numerator*rational.denominator - target.denominator*rational.numerator
                assert discrepancy % h == 0
                if discrepancy:
                    assert abs(discrepancy).bit_length() <= (1 << lag)*(bits+1)+height
                    different += 1
                else:
                    exact += 1
            previous.append((rational, height))
            state = (state*state - 2) % h
    print("Shared polynomial transitions, exact and modular", exact, different)


def cost(negative_count):
    m = EXPONENT - 1
    maximum = OFFSET + (1 << 28) - 1 + 4*(COUNT-1)
    assert maximum < 2*LIMIT
    print("Largest possible cross divisor", maximum)
    labels = WIDE_REMAINING+negative_count
    bytes_per_state = labels*m/8
    print("Labels, PB, write-only years at 320 GB/s", labels,
          bytes_per_state/1e15, bytes_per_state*(m-2)/320e9/31557600)
    print("Uniform Riesel and joined population ratios", 10_874_643/negative_count,
          (WIDE_REMAINING+10_874_643)/labels)
    width = m*labels
    overhead = 1024*m + 1
    span = width.bit_length()
    for lag in (1, 2, 4, 6, 8, 9, 10):
        degree = 1 << lag
        block = (span + lag - 1)//lag + 1
        count = ((m-3)//lag + 1)//block
        charge = (width - degree*(overhead+1) - overhead)//degree + 1
        assert charge + overhead < 1 << span
        print("Lag, block, count, bits, years", lag, block, count, charge,
              charge*count/8/320e9/31557600)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--export", action="store_true", help="Create the delta if absent")
    parser.add_argument("--rebuild", action="store_true", help="Regenerate all source transfers")
    parser.add_argument("--quick", action="store_true", help="Verify the delta without the old mask")
    options = parser.parse_args()
    ctx.threads = 1
    controls()
    grouped_controls()
    if options.quick:
        cost(10_874_643 - len(read_delta()))
    else:
        result = riesel_mask(options.rebuild, options.export)
        cost(int(np.bitwise_count(result).sum()))
