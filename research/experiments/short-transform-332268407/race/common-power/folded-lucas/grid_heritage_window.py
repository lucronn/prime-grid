"""Verify the 2^40 screen and bound shared modular exponentiation on any subset."""
from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import legendre

from grid_heritage_adaptive import D, FIRST, STOP, W
from grid_heritage_density import active, candidates
from grid_heritage_orbits import panel
from grid_strip_holdout import small_primes

PATH = Path(__file__).with_suffix(".bits")
DIGEST = "28f585632667c56844b3fa59ea48f6276e8ac6be2456cf6c074199c07e52ed77"
BITS = 332_192_809
YEAR = 365*86400*320_000_000_000*8


def survivors():
    """One bit per t, starting at FIRST with the low bit first."""
    data = PATH.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("The saved mask differs from the checked mask")
    return np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").astype(bool)


def roots(q):
    c = -pow(W, -D, q) % q
    root = fmpz(c)
    for _ in range(22):
        root = root.sqrtmod(q)
    r = 2
    while legendre(r, q) != -1:
        r += 1
    step = pow(r, (q-1)//(2*D), q)
    assert pow(step, D, q) == q-1 and pow(int(root), 2*D, q) == c
    return int(root), step


def first_divisors(primes):
    """Return one-based indices into a sorted list of active trial primes."""
    if not 1 <= len(primes) <= 65_535:
        raise ValueError("The one-based witness indices must fit in 16 bits")
    start = process_time()
    rows = [(q, *roots(q)) for q in primes]
    print("Active primes, root setup CPU s", len(rows), process_time()-start)
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)/"sieve"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             "-Wpedantic", "-Werror", Path(__file__).with_suffix(".cpp"), "-o", dest], check=True)
        parameters = "".join(f"{q} {r} {s}\n" for q, r, s in rows)
        buf = check_output([dest], input=parameters.encode())
    witness = np.frombuffer(buf, dtype=np.uint16)
    assert len(witness) == STOP-FIRST and witness.max() <= len(primes)
    return witness


def sieve():
    eligible = candidates(D, 1 << 40)
    primes = [q for q in eligible if active(W, q)]
    assert (len(eligible), len(primes)) == (19_588, 9_762)
    assert primes[29] < 1 << 32 < primes[30]
    witness = first_divisors(primes)
    digest = sha256(witness.astype("<u2", copy=False).tobytes()).hexdigest()
    assert digest == "27a143f015aa36411fd6739d6d3016fd154d2a6f06b3e0dc44f049c70934a6f4"
    small, original = panel()
    assert np.array_equal((witness == 0) | (witness > 30), original)
    subset = witness.astype("<u2", copy=True)
    subset[small == 0] = 0
    assert sha256(subset.tobytes()).hexdigest() == (
        "66c5a98c9a793dfc409680b5249caf50e6a7bcb941af193f5e916b1d9cbaa816")
    start = process_time()
    for i in np.flatnonzero(witness):
        q = primes[int(witness[i])-1]
        t = FIRST+int(i)
        assert pow(W*t*t, D, q) == q-1
    print("All first divisors checked by substitution, CPU s", process_time()-start)
    rng = np.random.default_rng(2310)
    for i in rng.choice(np.flatnonzero((small == 0) & (witness == 0)), 16, replace=False):
        b = W*(FIRST+int(i))**2
        assert all(pow(b, D, q) != q-1 for q in eligible)
    packed = np.packbits(witness == 0, bitorder="little").tobytes()
    assert sha256(packed).hexdigest() == DIGEST
    if PATH.exists():
        assert PATH.read_bytes() == packed
    else:
        with PATH.open("xb") as dest:
            dest.write(packed)
    return original, small != 0


def largest_primes():
    """Strip each small prime power. A residual prime beats every stripped prime."""
    largest = np.ones(STOP-FIRST, dtype=np.int32)
    cofactor = np.arange(FIRST, STOP, dtype=np.int32)
    for p in small_primes(isqrt(STOP-1)):
        largest[-FIRST % p::p] = p
        power = p
        while power < STOP:
            cofactor[-FIRST % power::power] //= p
            power *= p
    return np.maximum(largest, cofactor)


def rates(largest, keep):
    primes, counts = np.unique(largest[keep], return_counts=True)
    # i = floor(log2 p), j = ceil(log2 floor((STOP-1)/p)).
    i = np.searchsorted(1 << np.arange(1, 27), primes, side="right")
    j = np.searchsorted(1 << np.arange(0, 27), (STOP-1)//primes, side="left")
    assert counts.max() < 1 << 24 and j.max() < 32
    print("Distinct largest primes, sum of floor logs", len(primes), i.sum())
    # Group identical triples before computing the bit counts with unbounded integers.
    codes, frequency = np.unique(((32*i+j) << 24)+counts, return_counts=True)
    for code, multiplicity in zip(codes.tolist(), frequency.tolist()):
        pair, capacity = divmod(code, 1 << 24)
        floor_log, upper = divmod(pair, 32)
        denominator = BITS + (capacity-1)*2*D*upper
        bits = (2*D-64)*floor_log*BITS**2//denominator
        yield bits, multiplicity*capacity


def price(schedule, count):
    total = 0
    for bits, capacity in schedule:
        used = min(count, capacity)
        total += used*bits
        count -= used
        if not count:
            return total
    raise ValueError("Too few multipliers")


def capacity(schedule):
    budget = YEAR
    count = 0
    for bits, size in schedule:
        if budget < bits*size:
            return count+budget//bits
        count += size
        budget -= bits*size
    return count


def audit(largest, keep, needed):
    schedule = sorted(rates(largest, keep))
    size = int(keep.sum())
    assert sum(count for _, count in schedule) == size
    limit = capacity(schedule)
    assert price(schedule, limit) <= YEAR < price(schedule, limit+1)
    print("One-year capacity upper bound", limit)
    for k in (needed, size):
        bits = price(schedule, k)
        print("Count, lower bound on bits written, years", k, bits, bits/YEAR)
    return limit, price(schedule, needed)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="rerun every sieve and check the saved bits")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.threads = 1
    if args.rebuild:
        original, part = sieve()
    keep = survivors()
    assert len(keep) == STOP-FIRST and keep.sum() == 6_450_191
    assert D*arb(W*FIRST**2).log() > BITS*arb(2).log()
    chance = arb.const_euler().exp()*40/BITS
    needed = int((-arb(2).log()/(1-chance).log()).ceil().unique_fmpz())
    print("Optimistic model through 2^40", chance.str(14), needed)
    assert needed == 3_232_021
    largest = largest_primes()
    assert audit(largest, keep, needed) == (1_878_397, 827_738_327_962_291_549_589)
    if args.rebuild:
        assert audit(largest, part & keep, needed) == (1_878_388, 827_752_261_012_991_533_643)
        assert audit(largest, original, 4_029_466) == (2_342_238, 834_437_925_706_163_396_917)


if __name__ == "__main__":
    main()
