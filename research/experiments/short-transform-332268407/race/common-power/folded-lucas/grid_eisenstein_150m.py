"""Extend the 75M Eisenstein grid with one remainder tree and one line per split prime."""
from hashlib import sha256
from math import ceil, comb, expm1, log, log1p, prod
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx
from gmpy2 import mpz

from grid_eisenstein_monomial import B, YEAR, parameters
from grid_eisenstein_slice import prime_range
from grid_eisenstein_wheel import CUTOFF, M, TEST_END, build

LAST = 150_000_000
OUTPUT = Path(__file__).with_name("grid_eisenstein_150m.bin")
FIRST_DIGEST = "39db3214aee6e6f3a5b8dd80e34e5f5c4610ad7c4538849a5cfb9a8a4ce2638b"
WITNESS_DIGEST = "10959fe52dd8736ac87b2df1ff4516dfa2495c74b6e47c6d311da390205403c5"
FINAL_DIGEST = "4b11f30ff916f35affd8ea6a03895692fc7303ee927839c2367f4d1e1ea86434"


def seconds():
    child = getrusage(RUSAGE_CHILDREN)
    return process_time()+child.ru_utime+child.ru_stime


def trials():
    """Return split primes and the all-prime screening log for this extension."""
    parts = []
    log_survival = 0.
    for first in range(CUTOFF+1,LAST+1,2_500_000):
        primes = np.array(prime_range(first,min(first+2_499_999,LAST)),dtype=np.uint32)
        log_survival += float(np.log1p(-1.0/primes).sum())
        parts.append(primes[primes % 3 == 1])
    return np.concatenate(parts), log_survival


def reduce_nodes(values, multiplier):
    levels = []
    while len(values) > 1:
        levels.append(values)
        paired = [values[i]*values[i+1] for i in range(0,len(values)-1,2)]
        if len(values)%2:
            paired.append(values[-1])
        values = paired
    residues = [multiplier % values[0]]
    while levels:
        residues = [residues[i//2] % d for i,d in enumerate(levels.pop())]
    return residues


def remainders(primes, multiplier):
    """Build a GMP product tree over short blocks and descend with shrinking remainders."""
    stride = 32
    blocks = [mpz(prod(primes[i:i+stride].tolist())) for i in range(0,len(primes),stride)]
    small = reduce_nodes(blocks,multiplier)
    result = np.empty(len(primes),dtype=np.uint32)
    for index,r in enumerate(small):
        start = index*stride
        result[start:start+stride] = [int(r % q) for q in primes[start:start+stride].tolist()]
    assert (result > 0).all() and (result < primes).all()
    return result


def enumerate_lines(split, primes, residues):
    header = f"{len(split)}\n" + " ".join(map(str,split)) + f"\n{M}\n"
    table = np.column_stack((primes,residues))
    assert table.dtype == np.uint32
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"slopes"
        source = Path(__file__).with_name("grid_eisenstein_slopes.cpp")
        run(["clang++","-O3","-std=c++17","-Wall","-Wextra",str(source),"-o",binary],check=True)
        result = run([binary,"--wheel"],input=header.encode()+table.tobytes(),stdout=PIPE,check=True)
    records = np.frombuffer(result.stdout,dtype=np.uint32).reshape(-1,3)
    a,b,q = records.T
    order = np.lexsort((b,a,q))
    return records[order].astype("<u4",copy=False)


def verify(records, primes, residues):
    a,b,q = records.astype(np.uint64).T
    assert ((a & b & 1) == 1).all()
    assert ((a < 131072) & (b < 131072)).all()
    assert (records[1:] != records[:-1]).any(axis=1).all()
    d = (a*a+3*b*b)//4
    assert (d < 2**32).all()
    index = np.searchsorted(primes,q)
    assert (primes[index] == q).all()
    z = residues[index].astype(np.uint64)
    # Recompute the powers on the reported lines using vectorized left-to-right updates.
    power = np.ones_like(z)
    for bit in bin(M)[2:]:
        power = power*power % q
        if bit == "1":
            power = power*3 % q
    z = z*power % q
    assert ((d + (z*(z+1) % q)*(a*a % q)) % q == 0).all()


def overlap_counts(records):
    a, b, q = records.T
    divisors, counts = np.unique(q, return_counts=True)
    assert np.bincount(counts).tolist() == [0, 555071, 100971, 11471, 928, 65, 1]
    shared = np.repeat(counts > 1, counts)
    coordinates = (a.astype(np.uint64) << 32) | b
    shared_count = len(np.unique(coordinates[shared]))
    assert shared_count == 239_020
    best = int(divisors[counts.argmax()])
    slopes = {int(y)*pow(int(x), -1, best) % best for x,y in records[q == best, :2]}
    assert best == 97_836_637 and slopes == {46_977_231, 50_859_406}
    print("Positions sharing a divisor, most frequent prime and coordinates",
          shared_count, best, records[q == best, :2].tolist())


def model_limits():
    """Bound the generic sieve product via Dusart, Theorem 6.12 (2010)."""
    with ctx.workprec(144):
        log_y = arb(LAST).log()
        log_two = arb(2).log()
        log_128 = 128*log_two
        shared_limit = 2*B*B / arb(3).sqrt()
        assert 4_959_401_049 < shared_limit < 4_959_401_050
        print("Upper endpoint for a shared prime", shared_limit)
        for cutoff, log_x, ceiling in (
            ("shared", shared_limit.log(), 1187),
            ("64-bit", 64*log_two, 2358),
            ("128-bit", log_128, 4716),
        ):
            ratio = log_x/log_y * (1+1/(5*log_y**2))/(1-1/(5*log_x**2))
            assert ratio*1000 < ceiling
            print("Upper bound on generic enrichment", cutoff, ratio)
        # A 110,000-fold target requires a cutoff above 2^128. Keep
        # the denominator correction at 128 bits for a conservative bound.
        bits = 110_000*log_y*(1-1/(5*log_128**2))/((1+1/(5*log_y**2))*log_two)
        assert bits > 2_985_881
        print("Generic 110000-fold gain requires log2(cutoff) above", bits)


def summarize(records, population, log_survival, survival):
    a,b,q = records.T
    coordinates = (a.astype(np.uint64) << 32) | b
    for stop in (TEST_END,100_000_000,125_000_000,LAST):
        end = np.searchsorted(q,stop,side="right")
        excluded = np.unique(coordinates[:end])
        digest = sha256(excluded.astype("<u8",copy=False).tobytes()).hexdigest()
        if stop == TEST_END:
            assert digest == FIRST_DIGEST and end == 15441
        if stop == LAST:
            assert digest == FINAL_DIGEST and len(excluded) == 780_641
        print("Stop, divisibilities, excluded, unresolved, coordinate digest",
              stop,end,len(excluded),population-len(excluded),digest)
    generic = -population*expm1(log_survival)
    fraction = (population-len(excluded))/population
    p = 1/(100000010.62707*log(10)*survival)
    p_after = p/fraction
    half = ceil(-log(2)/log1p(-p_after))
    assert half == 4_760_157
    print("Expected exclusions, survival, modeled tests and seconds",generic,fraction,half,YEAR/half)
    # Use the existing whole-grid upper bound on duplicated bits in the lcm.
    bits = half*332_192_806 - 1_028_988_264_776
    print("Minimum dense TB and write years", bits/8e12, bits*332_192_804/(8*320e9*YEAR))
    overlap_counts(records)
    model_limits()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = seconds()
    split,a = parameters()
    factor,_,survival = build()
    multiplier = factor*a*a
    assert int(multiplier % 1_000_000_007) == 249_542_350
    primes,log_survival = trials()
    assert len(primes) == 2_024_929
    prepared = seconds()
    print("Split primes, preparation CPU seconds",len(primes),prepared-start)
    residues = remainders(primes,multiplier)
    reduced = seconds()
    print("Remainder tree CPU seconds",reduced-prepared)
    records = enumerate_lines(split,primes,residues)
    assert records.shape == (795_469, 3)
    scanned = seconds()
    print("Lines with hits, scan CPU seconds incl. compile",len(np.unique(records[:,2])),scanned-reduced)
    verify(records,primes,residues)
    summarize(records,4*comb(len(split),2),log_survival,survival)
    data = records.tobytes()
    digest = sha256(data).hexdigest()
    assert digest == WITNESS_DIGEST
    print("Sorted a,b,q file bytes and digest",len(data),digest)
    if OUTPUT.exists():
        assert sha256(OUTPUT.read_bytes()).hexdigest() == digest
    else:
        with TemporaryDirectory(dir=OUTPUT.parent) as tmp:
            staged = Path(tmp)/OUTPUT.name
            staged.write_bytes(data)
            staged.replace(OUTPUT)
    print("Total CPU seconds",seconds()-start)


if __name__ == "__main__":
    main()
