"""Small-conductor divisor sums, complete tiny blocks and conditional proof prices."""

from collections import Counter
from fractions import Fraction
from math import ceil, comb, expm1, gcd, isqrt, log, log1p, prod

from binary_rank import timed
from cf_sieve import prime_quotients
from cubic_norm import pentagonal
from cycle_bit import SQUARE_SECONDS
from dyadic_mass import all_divisors
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from primitive import divisors
from probe import HI, YEAR
from structure import primes_through


R = 2_147_482_687*2**32+1
Q = 2*R+1
C = 33_554_527
S = 112_000_000
K_BITS = 220_192_744
LOW_BITS = S+K_BITS+63
HIGH_BITS = LOW_BITS+2
SMALL = primes_through(41)[1:]
J = prod(SMALL)
DEPTH = 25
BLOCK = 1 << DEPTH
TAKE = 7_000_000
MIN_BLOCK_BITS = K_BITS-J.bit_length()-DEPTH-1
RATE = Fraction(17_810_724*DEPTH, 10**7*HIGH_BITS)
UPPER = Fraction(17_810_724*DEPTH*Q, 10**7*LOW_BITS*(Q-1))
PROOF = (2*HIGH_BITS-S+4)*SQUARE_SECONDS


def constants():
    assert R < 2**64 and R-1 == (R >> 32) << 32
    assert pow(3, (R-1)//2, R) == R-1
    assert 2**63 < Q < 2**64 and pow(2, R, Q) == Q-1 and gcd(3, Q) == 1
    assert R > HIGH_BITS+1
    assert C > BLOCK and C % 8 == 7 and C % 5 == 2
    assert all(C % p for p in primes_through(isqrt(C)))
    assert pow(C, R, Q) == Q-1
    assert HIGH_BITS+2 < 3*S
    assert 3010299956639811*LOW_BITS > 99_999_999*10**16
    assert 3010299956639812*HIGH_BITS < 100_000_000*10**16
    assert MIN_BLOCK_BITS > 220_000_000
    print("R, Q, C, J, log2 block lower, bit interval", R, Q, C, J,
          MIN_BLOCK_BITS, LOW_BITS, HIGH_BITS)


def errors():
    counts, _ = prime_quotients(DEPTH)
    prime_count = counts[BLOCK]-1
    primorial_bits = sum(i*(counts[2**i]-counts[2**(i-1)]) for i in range(2, DEPTH+1))
    assert primorial_bits+128 < MIN_BLOCK_BITS
    density = Fraction(62, 1000)*prod(Fraction(p, p-1) for p in SMALL)
    mean = BLOCK*density
    assert mean > TAKE
    short = mean/(mean-TAKE)**2 + Fraction(1, 2**128)
    # Over a uniform block followed by a uniform raw position the start is contiguous.
    half_bits = (HIGH_BITS+1)//2
    assert half_bits+128 < MIN_BLOCK_BITS+DEPTH
    false = 2*BLOCK*((1+half_bits*HI)/(Q-1)+Fraction(1, 2**128))
    assert false < Fraction(1, 1000)
    print("TF25 primes, primorial bit ceiling, minimum mean, shortage, false",
          prime_count, primorial_bits, float(mean), float(short), float(false))
    return short, false


def hit_lower(size):
    lower = 0
    for order in range(1, 21):
        if order % 2:
            loss = Fraction(order**2, 2*(BLOCK-order)) if order > 1 else 0
            lower += comb(size, order)*RATE**order*(1-loss)
        else:
            lower -= comb(size, order)*UPPER**order
    return lower


def prices():
    short, false = errors()
    hit = hit_lower(TAKE)
    draw_failure = Fraction(1, 2**128)
    lower = hit-short-false-draw_failure
    assert lower > Fraction(1, 2)
    median = ceil(log(.5)/log1p(-float(RATE)))
    assert median < TAKE
    print("base rate, independent median, at least one, after losses",
          float(RATE), median, float(hit), float(lower))
    for width in (0, .25, .5, 1):
        mixture = sum(-expm1(TAKE*log1p(-float(RATE)*(1+sign*width)))
                      for sign in (-1, 1))/2
        print("half-width, independent mixture less losses", width,
              mixture-float(short+false+draw_failure))
    calls = 1+(TAKE-1).bit_length()
    for ratio in (1, 2, 3):
        price = ratio*PROOF
        room = (YEAR-76)*86400-Fraction(BLOCK, 1000)-2*price
        print("cost multiplier, days per path, direct T4-years, seconds/position, days/query",
              ratio, float(price/86400), float((median+1)*price/(86400*YEAR)),
              float(room/TAKE), float(room/(86400*calls)))
        if room > price:
            print("repeat after a false hit, days/query", float((room-price)/(2*calls*86400)))
    print("raw bitmap bytes, max literal product bytes, calls",
          BLOCK//8, (HIGH_BITS*TAKE+7)//8, calls)


def local_sigma(parts, q):
    return prod(sum(p**j for j in range(e+1)) % q for p, e in parts) % q


def pentagonal_prefix(limit):
    # -x E'(x)/E(x), where E is Euler's pentagonal series.
    terms = sorted((d, sign) for d, sign in pentagonal(limit+1) if d)
    result = [0]*(limit+1)
    for n in range(1, limit+1):
        for d, sign in terms:
            if d > n:
                break
            result[n] -= sign*(n if n == d else result[n-d])
    return result


def local_checks():
    series = pentagonal_prefix(2047)
    for n in range(1, len(series)):
        assert series[n] == sum(divisors(n))
    print("pentagonal coefficients", len(series)-1)
    primes = primes_through(64)
    stats = Counter()
    examples = {}
    for n in range(1, 4096, 2):
        parts = factor(n, primes)
        total = sum(divisors(n))
        for q in (11, 23, 47, 107, 167):
            assert total % q == local_sigma(parts, q)
            bad = any(p % q == q-1 and e % 2 for p, e in parts)
            guarded = all(e+1 < (q-1)//2 for p, e in parts)
            stats["pairs"] += 1
            stats["guarded"] += guarded
            stats["zero"] += total % q == 0
            if (total % q == 0) != bad:
                assert not guarded
                stats["unguarded mismatch"] += 1
                examples.setdefault(q, (n, parts))
    print("local orders", dict(stats), examples)


def blocks():
    seen = set()
    rows = []
    rejected = Counter()
    for q in (11, 23, 47):
        for s in (6, 7, 8, 9):
            h = q << s
            k = 3*pow(h, -1, 5) % 5
            for b in range(24):
                raw = [h*(k+5*(4*b+i))-1 for i in range(4)]
                if 4*(raw[-1]+1) >= 1 << (3*s):
                    rejected["size"] += 1
                    continue
                if seen.intersection(raw):
                    rejected["overlap"] += 1
                    continue
                seen.update(raw)
                rows.append((q, [n for n in raw if gcd(n, 3*5*7) == 1]))
    return rows, rejected


def first_zero(values, q, stats):
    # Each oracle call reconstructs the sum from the individual divisor lists.
    def query(part):
        stats["calls"] += 1
        result = 1
        for n in part:
            stats["individual evaluations"] += 1
            result = result*sum(divisors(n)) % q
        return result == 0

    if not values or not query(values):
        return None
    current = values
    while len(current) > 1:
        split = len(current)//2
        current = current[:split] if query(current[:split]) else current[split:]
    return current[0]


def compare():
    times = Counter()
    with timed(times, "setup"):
        rows, rejected = blocks()
    with timed(times, "extra"):
        trial = primes_through(97)
    stats = Counter()
    expected = set()
    factors = primes_through(isqrt(max(n for q, row in rows for n in row)))
    for q, row in rows:
        labels = {n: factor(n, factors) for n in row}
        hits = {n for n in row if labels[n] == [(n, 1)]}
        expected.update(hits)
        stats["prime blocks"] += bool(hits)
        stats["survivors"] += len(row)
        stats["primes"] += len(hits)
        for n in row:
            assert all(gcd(n, m) == 1 for m in row if n != m)
            assert certify(n) == fibonacci_replay(n) == (n in hits)
            if n not in hits and sum(divisors(n)) % q == 0:
                stats["false zeros"] += 1
                if not any(1 < d <= isqrt(n) and d % q in (1, q-1) for d in divisors(n)):
                    stats["outside small-divisor bound"] += 1
                    assert any(e+1 >= (q-1)//2 for p, e in labels[n])
        for mask in range(1 << len(row)):
            part = [n for j, n in enumerate(row) if mask >> j & 1]
            parts = [item for n in part for item in labels[n]]
            assert local_sigma(parts, q) == sum(all_divisors(part)) % q
            stats["subsets"] += 1
    print("complete blocks", len(rows), dict(rejected), dict(stats))
    for mode in ("uniform", "TF97", "individual", "uniform first", "TF97 first", "bisection"):
        counters = Counter()
        found = set()
        with timed(times, mode):
            for q, row in rows:
                if mode == "bisection":
                    remaining = row[:]
                    for _ in range(2):
                        n = first_zero(remaining, q, counters)
                        if n is None:
                            break
                        counters["tests"] += 1
                        if certify(n):
                            assert fibonacci_replay(n)
                            found.add(n)
                            break
                        counters["false proposals"] += 1
                        remaining.remove(n)
                    continue
                chosen = row
                if mode.startswith("TF97"):
                    chosen = [n for n in row if all(n % p or n == p for p in trial)]
                if mode == "individual":
                    chosen = [n for n in row if sum(divisors(n)) % q == 0]
                for n in chosen:
                    counters["tests"] += 1
                    if certify(n):
                        assert fibonacci_replay(n)
                        found.add(n)
                        if mode.endswith("first"):
                            break
        assert found <= expected
        missed_blocks = sum(bool(expected.intersection(row)) and not found.intersection(row)
                            for _, row in rows)
        seconds = times["setup"]+times[mode]+(times["extra"] if mode.startswith("TF97") else 0)
        print(mode, dict(counters), "hits, missed primes, missed blocks, ms",
              len(found), len(expected-found), missed_blocks, seconds*1000)


if __name__ == "__main__":
    constants()
    prices()
    local_checks()
    compare()
