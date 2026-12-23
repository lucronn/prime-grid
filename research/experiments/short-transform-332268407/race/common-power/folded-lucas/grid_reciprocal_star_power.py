"""Three common powers and short corrections for a translated prime search."""
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from math import gcd, lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_common_budget import BANDWIDTH, YEAR
from grid_radial_step import FILE, SIZE, check
from grid_reciprocal_cuts import verify_cut
from grid_reciprocal_star_bounds import ANY_ROWS, ROWS, T, TRIALS
from grid_reciprocal_template import MIN_W
from grid_reciprocal_wide import BITS, HEIGHT, LEAVES, LOWER, N, Y


@dataclass(frozen=True)
class Position:
    n: int
    offset: int
    wrap: int
    d: int


def positions(q, wheel, v, z, offsets, width):
    """Only instantiate actual labels for the reduced experiments."""
    inverse = pow(wheel, -1, v)
    for t in offsets:
        assert 0 <= t < v
        wrap = -(z+t)*inverse % v
        if wrap == v-1 and z+t >= wheel:
            wrap = -1
        c, rem = divmod(z+t+wrap*wheel, v)
        assert rem == 0 and 0 <= c < wheel
        if gcd(1+q*c, wheel) != 1:
            continue
        for d in range(1, width+1):
            n = 1+q*(c+wheel//d)
            assert wheel % d == 0 and d < v
            assert v*d*(n-1) == q*(d*z+d*t+(v+d*wrap)*wheel)
            yield Position(n, t, wrap, d)


def pooled(base, multiplier, wheel, z, v, labels, modulus=None):
    """Return base^(multiplier*v*d*(n-1)/q) for each label, reduced locally."""
    common = modulus if modulus is not None else prod((s.n for s in labels), start=fmpz(1))
    unit = pow(fmpz(base), multiplier, common)
    start = pow(unit, z, common)
    step = pow(unit, wheel, common)
    values = []
    for s in labels:
        n = s.n if modulus is None else modulus
        x = pow(unit % n, s.offset*s.d, n)
        y = pow(start % n, s.d, n)
        w = pow(step % n, v+s.d*s.wrap, n)
        values.append((x*y % n)*w % n)
    return values


def independent(base, multiplier, q, v, labels, modulus=None):
    return [pow(fmpz(base), multiplier*v*s.d*((s.n-1)//q),
                s.n if modulus is None else modulus) for s in labels]


def verify_batches():
    """Compare the common powers, the short screen and a deterministic certificate."""
    factors = (101, 103)
    q = prod(factors)
    r = factors[0]
    wheel = 2520 << 8
    v = 97
    rng = Random(1317041)
    counts = Counter()
    assert 2*q*wheel < q**3
    for z in [0, wheel-1, wheel-v+1, *(rng.randrange(wheel) for _ in range(64))]:
        tickets = [*range(v), 0, v-1]
        labels = list(positions(q, wheel, v, z, tickets, 4))
        for start in range(0, len(labels), 8):
            block = labels[start:start+8]
            base = rng.randrange(2, 2**34)
            values = pooled(base, q//r, wheel, z, v, block)
            roots = pooled(base, 1, wheel, z, v, block)
            assert values == independent(base, q//r, q, v, block)
            assert roots == independent(base, 1, q, v, block)
            for item, value, root in zip(block, values, roots, strict=True):
                n = item.n
                counts["labels"] += 1
                counts["negative wrap"] += item.wrap == -1
                passed = pow(value, r, n) == 1 and gcd(int(value)-1, n) == 1
                prime = bool(fmpz(n).is_prime())
                counts["primes"] += prime
                counts["passed"] += passed
                counts["composites passing"] += passed and not prime
                proof = verify_cut(n, factors, len(factors), [int(root)])
                assert not proof or (prime and passed)
                if prime:
                    h = (n-1)//q
                    assert passed == (base % n != 0 and pow(base, h*(q//r), n) != 1)
                    assert proof == all(pow(base, (n-1)//p, n) not in (0, 1) for p in factors)
                    if not proof:
                        assert any(verify_cut(n, factors, len(factors),
                                              [pow(b, h*v*item.d, n)]) for b in range(2, 20))
                    counts["primes certified including retries"] += 1
    assert 0 < counts["passed"] <= counts["labels"]
    assert counts["negative wrap"] > 0
    print("Batched verification", dict(counts))
    assert counts["labels"] == 6092 and counts["negative wrap"] == 12
    assert counts["primes"] == counts["primes certified including retries"] == 1163
    assert counts["passed"] == 1150 and counts["composites passing"] == 0


def recorded_steps():
    """Use two real 512-bit factors with complete proof chains in a scaled search."""
    with FILE.open("rb") as stream:
        records = [stream.read(SIZE) for _ in range(2)]
    seeds = {int.from_bytes(s[1:5], "big") for s in records}
    assert seeds == {391583741, 517636837} and all(fmpz(p).is_prime() for p in seeds)
    factors = [int(check(s, seeds)) for s in records]
    q, r = prod(factors), factors[0]
    width = 16
    wheel = int(fmpz.primorial_ui(251))*lcm(*range(1, width+1)) << 700
    v = 9_415_805_680_645_231_613
    assert fmpz(v).is_prime() and gcd(q, wheel*v) == 1 and 2*q*wheel < q**3
    rng = Random(1317041)
    z = rng.randrange(wheel)
    draws = [rng.randrange(v) for _ in range(256)]
    labels = list(positions(q, wheel, v, z, draws, width))[:256]
    assert len({s.n for s in labels}) == 256
    # The common powers are evaluated before any separate control.
    hits = []
    before = process_time()
    for start in range(0, len(labels), 2):
        group = labels[start:start+2]
        values = pooled(2, q//r, wheel, z, v, group)
        for rank, (s, x) in enumerate(zip(group, values, strict=True), start+1):
            if pow(x, r, s.n) == 1 and gcd(int(x)-1, s.n) == 1:
                hits.append(rank)
    after = process_time()
    # A failed base-two Fermat test proves compositeness. Verify every pass separately.
    reference = [i for i, s in enumerate(labels, 1) if pow(fmpz(2), s.n-1, s.n) == 1]
    assert hits == reference == [31, 174]
    print("Two-factor search, common screen and Fermat control CPU seconds",
          after-before, process_time()-after)
    for rank in hits:
        s = labels[rank-1]
        root, = pooled(2, 1, wheel, z, v, [s])
        assert verify_cut(s.n, factors, len(factors), [int(root)])
        assert verify(s.n, factors, 2)
        decimal = str(s.n)
        print("Prime rank, ticket, d, digits, decimal SHA-256",
              rank, s.offset, s.d, len(decimal), sha256(decimal.encode()).hexdigest())


def timed(action):
    times = []
    for _ in range(5):
        before = process_time()
        result = action()
        times.append(1000*(process_time()-before))
    return result, median(times)


def timings():
    rng = Random(322030800)
    v = 2**64-59
    assert fmpz(v).is_prime()
    factors = (101, 103)
    q = prod(factors)
    multiplier = q//factors[0]
    for bits, count in ((96, 8), (384, 8), (1536, 8), (1536, 32)):
        wheel = 2520 << bits
        z = rng.randrange(wheel)
        tickets = [rng.randrange(v) for _ in range(128)]
        labels = list(positions(q, wheel, v, z, tickets, 4))[:count]
        assert len(labels) == count
        direct, separate_ms = timed(lambda: independent(2, multiplier, q, v, labels))
        batch, grouped_ms = timed(lambda: pooled(2, multiplier, wheel, z, v, labels))
        assert direct == batch
        print("Distinct moduli, label bits, count, separate and grouped CPU ms",
              max(s.n.bit_length() for s in labels), count, separate_ms, grouped_ms)

    # Equal-modulus control isolates exponent reuse from growth in residue size.
    aux = fmpz(2)**607-1
    wheel = 2520 << 8192
    z = rng.randrange(wheel)
    tickets = [rng.randrange(v) for _ in range(360)]
    labels = list(positions(q, wheel, v, z, tickets, 4))[:128]
    direct, separate_ms = timed(lambda: independent(2, multiplier, q, v, labels, aux))
    batch, grouped_ms = timed(lambda: pooled(2, multiplier, wheel, z, v, labels, aux))
    assert len(labels) == 128 and batch == direct
    print("One auxiliary modulus, labels, separate and grouped CPU ms",
          len(labels), separate_ms, grouped_ms)


def bounds():
    two = arb(2)
    # For each raw uniform shift a composite passing the screen has a prime
    # divisor p <= sqrt(H), p=1 mod r. Sum over all possible p, even nonprimes.
    assert (T, TRIALS, ROWS, ANY_ROWS) == (5000, 50_000, 1100, 959)
    assert (BITS, LEAVES, HEIGHT) == (512, 216697, N+44)
    false = TRIALS*T*((1+arb(HEIGHT)*two.log()/2)*two**-511
                      + two**(HEIGHT//2-511-MIN_W))
    witness = TRIALS*T*(LEAVES*two**-511+two**-N)*(1+two**-19)
    assert false < two**-456 and witness < two**-465
    assert (T+1)*2**64 < 2**77 and T < 2**13
    print("Any spurious pass bound and missed order bound", false, witness)
    max_bits = N+24-LOWER
    stored = (max_bits+64*(ROWS+1)+7)//8
    previous = (max_bits*ROWS+7)//8
    print("Stored starting value, denominator and accepted offsets vs independent bytes",
          stored, previous)
    # This overlap estimate also applies with just 71,500 lift bits left.
    # Sum overlap costs on both possible wrap intervals, weighting their lengths.
    assert MIN_W == 221_243_969 and max_bits == 221_460_667
    loss = (max_bits+1)*(arb(1)/Y+2*two**-71_500)
    count = ANY_ROWS*T
    ratio = (count-1)*loss/(2*N)
    assert ratio < arb("0.01066")
    print("Expected shared bits upper per pair and expected relative width loss", loss, ratio)
    depth = (LOWER-BITS-1)+(MIN_W-1)
    for size in (T, count):
        bytes_lower = size*N//8
        years = arb(2)*bytes_lower*depth/(BANDWIDTH*YEAR)
        print("Labels, dense bytes, binary powering steps and traffic years at nominal width",
              size, bytes_lower, depth, years)

    # Given the entire screen, only the independent lift modulo W/P remains.
    # Charge the first m distinct labels of an all-negative branch. Each
    # nonempty batch may save less than one byte by rounding its width down.
    m = 370
    available = 8*BANDWIDTH*YEAR//(2*depth) + 8*m
    assert 366*N < available < 367*N
    excess = loss*(m*(m-1)//2)/(m*N-available)
    print("370 fit probability upper", excess)
    # Selberg sieve on all lifts. Exempting primes 1 mod r bounds even
    # composite one-factor passes, conditionally on the revealed residues.
    for bits, limit in [(4_801_969, "0.00751530"), (1_000_000, "0.035799"),
                        (100_000, "0.357412"), (71_500, "0.499918")]:
        log_z = (arb(bits)/2-18)*two.log()
        log_correction = two**-492+(1+log_z)*two**-511
        assert 2*log_correction < two**-479  # exp(x) <= 1+2x for 0 <= x <= 1.
        reach = arb("33.54966")*(1+two**-479)/log_z + two**-36
        success = (m-1)*reach+excess
        assert success < arb(limit)
        print("Unrevealed bits, pass upper per position and one-year success upper",
              bits, reach, success)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    bounds()
    verify_batches()
    recorded_steps()
    timings()
