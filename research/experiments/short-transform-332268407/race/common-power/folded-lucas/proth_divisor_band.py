"""Build and cross-check the trial mask, then bound shared-residue hit probabilities."""

from fractions import Fraction
import gzip
from hashlib import sha256
from math import comb, isqrt, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx

from proth_divisor_order import M, Q, WHEEL, WIDTH, family
from proth_divisor_recurrence import CUTOFF, factor_table
from sieve import prime_stats


HERE = Path(__file__).resolve().parent
LIMIT = 1 << 22
OLD_SIZE = 23_671_234
ARCHIVE = HERE/"proth_divisor_recurrence.factors.gz"
MASK = HERE/"proth_divisor_band.bits"
SURVIVORS = 11_592_535
MASK_DIGEST = "32c47224b2df5a62e4268e96b1a120d2366dbb0699b86e43a5fec20f82a46984"
RATE = Fraction(11_795_716, 10**14)


def primes(limit):
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if sieve[p]]


def compile_run(directory, name, data):
    exe = directory/name
    subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                    str(HERE/(name+".cpp")), "-o", str(exe)], check=True)
    start = perf_counter()
    result = subprocess.run([str(exe), str(LIMIT)], input=data, capture_output=True, check=True)
    elapsed = perf_counter()-start
    assert len(result.stdout) == 1 << (WIDTH-3)
    print(name, "wall seconds", round(elapsed, 3), flush=True)
    print(result.stderr.decode().strip(), flush=True)
    return result.stdout, result.stderr.decode().splitlines()


def trials(directory, factors, count):
    limbs = "".join(f"{p >> 64} {p % (1 << 64)}\n" for p in factors)
    first, rows = compile_run(directory, "proth_divisor_band", limbs.encode())
    progress = [list(map(int, row.split()[:4])) for row in rows]
    assert progress[0] == [CUTOFF, 251, 68_650_068, 23_816_454]
    assert progress[1] == [65536, 6537, 95_591_577, 15_941_724]
    limit, tested, incidences, survivors = progress[-1]
    assert limit == LIMIT and tested == count-5
    assert survivors == int.from_bytes(first, "little").bit_count()
    second, check = compile_run(directory, "proth_divisor_band_check", b"")
    assert list(map(int, check[-1].split())) == [tested, incidences]
    assert first == second and incidences == 116_952_624 and survivors == SURVIVORS+10
    print("Trial mask SHA-256:", sha256(first).hexdigest())
    return bytearray(first)


def apply_archive(mask, factors, orders):
    records = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(records).hexdigest() == "302881129d6695c03e9567169327d1dea6441744f45d3314231382f7e1e68773"
    powers = {p: pow(2, M, p) for p in orders}
    offset = rows = extra = 0
    last = -1
    while offset < len(records):
        label = int.from_bytes(records[offset:offset+4], "big")
        size = records[offset+4]
        offset += 6
        assert last < label < 1 << WIDTH and size > 0
        last = label
        live = mask[label//8] & (1 << (label % 8))
        for _ in range(size):
            r = int.from_bytes(records[offset:offset+20], "big")
            offset += 20
            if live:
                h = prod(a for i, a in enumerate(factors) if label & (1 << i))
                assert r > LIMIT and (1 + powers[r]*h) % r == 0
        if live:
            extra += 1
            mask[label//8] ^= live
        rows += 1
    assert rows == 145_220 and offset == len(records)
    assert extra == 10
    print("Archive exclusions beyond trial limit:", extra)
    return int.from_bytes(mask, "little").bit_count()


def conservative_rate(trial, orders, factors):
    ctx.prec = 128
    local = arb(1)
    for p in trial:
        local *= arb(p-1)/p
    for p in orders:
        if p > LIMIT:
            local *= arb(p-1)/p
    rate = 1/(arb(M+prod(factors).bit_length())*arb(2).log()*local)
    scale = 10**14
    rounded = int((rate*scale).floor().unique_fmpz())
    print("Modeled marginal, rounded down:", rounded, "/", scale)
    return Fraction(rounded, scale)


def factorial_bounds(size, rate):
    """Bounds on E[binomial(X,k)] in the shared-residue model."""
    lower = [Fraction(1)]
    upper = [Fraction(1)]
    for k in range(1, 13):
        pairs = comb(k, 2)
        center = comb(size, k)*rate**k
        lower.append(center*(1 - Fraction(pairs, LIMIT-k-1)))
        upper.append(center/(1 - Fraction(pairs*144, LIMIT-k)))
    return lower, upper


def probability_bounds(size, rate):
    lower, upper = factorial_bounds(size, rate)

    def exact_hits(j, last):
        # Odd truncation after j gives a lower bound, even gives an upper bound.
        positive, negative = (lower, upper) if (last-j) % 2 else (upper, lower)
        value = 0
        for k in range(j, last+1):
            sign = (-1)**(k-j)
            terms = positive if sign == 1 else negative
            value += sign*comb(k, j)*terms[k]
        return value

    any_hit = 1-exact_hits(0, 12), 1-exact_hits(0, 11)
    up_to_two = exact_hits(1, 10)+exact_hits(2, 11), exact_hits(1, 11)+exact_hits(2, 12)
    return any_hit, up_to_two


def planning(size, trial, orders, factors):
    assert (LIMIT**145)*WHEEL*Q > prod(factors)
    rate = conservative_rate(trial, orders, factors)
    assert rate == RATE and Q > LIMIT and Q not in orders
    for subset in (size, 6_700_000, 6_000_000):
        assert subset <= size
        print("Labels, mean, seconds per label:", subset, float(subset*rate), 27_022_998/subset)
        for title, pair in zip(("any hit", "one or two"), probability_bounds(subset, rate)):
            print(title, *(float(x) for x in pair))
    print("Reduction over previous survivor list:", OLD_SIZE-size, OLD_SIZE/size)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    start = perf_counter()
    factors = family()
    trial = primes(LIMIT)
    assert (len(trial), sum(trial)) == prime_stats(LIMIT)
    orders = factor_table()
    with TemporaryDirectory(dir=HERE) as temp:
        directory = Path(temp)
        mask = trials(directory, factors, len(trial))
        size = apply_archive(mask, factors, orders)
        assert size == SURVIVORS and sha256(mask).hexdigest() == MASK_DIGEST
        print("Merged survivors, SHA-256:", size, sha256(mask).hexdigest())
        planning(size, trial, orders, factors)
        saved = directory/MASK.name
        saved.write_bytes(mask)
        saved.replace(MASK)
    print("Total elapsed seconds:", round(perf_counter()-start, 3))


if __name__ == "__main__":
    main()
