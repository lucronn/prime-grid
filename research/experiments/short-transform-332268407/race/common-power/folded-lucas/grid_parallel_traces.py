"""Exact early signed traces on the million-label Proth grid and a wide-grid bound."""
from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, gcd, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from grid_flat_transfer import mertens
from grid_parallel_predict import COLS, M, PRIMES, PROBES, ROWS, SIDE, screens, small_primes


def multiply(factors):
    while len(factors) > 1:
        half = len(factors)//2
        factors = [factors[2*i]*factors[2*i+1] for i in range(half)]+factors[2*half:]
    return factors[0]


def order_blocks(limit):
    """Split the lcm of 9^i−1 after removing all screened primes."""
    block = multiple = fmpz(1)
    wheel = fmpz(prod(PRIMES))
    for t in range(1, limit+1):
        term = fmpz(9)**t-1
        increment = term//term.gcd(multiple)
        multiple *= increment
        common = wheel.gcd(increment)
        while common > 1:
            increment //= common
            common = increment.gcd(common)
        block *= increment
        if block.bit_length() >= 480:
            yield block
            block = fmpz(1)
    if block > 1:
        yield block


def marked(blocks, m, rows, cols):
    """Evaluate all row products. Only revisit individual entries on nonunit lines."""
    base = multiply([fmpz_poly([1, u]) for u in rows])
    labels = {}
    for mod in blocks:
        step = pow(fmpz(2), m, mod)
        ring = fmpz_mod_poly_ctx(mod)
        points = [int(step*v % mod) for v in cols]
        values = ring(base).multipoint_evaluate(points)
        for j, value in enumerate(values):
            common = fmpz(int(value)).gcd(mod)
            if common == 1:
                continue
            common = int(common)
            z = points[j] % common
            for i, u in enumerate(rows):
                if gcd(1+z*u, common) > 1:
                    # A cell can skip every block coprime to its modulus.
                    labels[i, j] = labels.get((i, j), 1)*int(mod)
    return labels


def witness_ids(ids):
    """Recover both follow-up masks independently from the diagonal identities."""
    u = np.array(ROWS)[ids//SIDE]
    v = np.array(COLS)[ids % SIDE]
    h = u*v
    divisors = set()
    for swap, a, _ in PROBES[::2]:
        d = a*a*v+u if swap else a*a*u+v
        d //= d & -d
        ds, inverse = np.unique(d, return_inverse=True)
        offsets = np.fromiter((pow(2, -M, int(k)) for k in ds), dtype=np.int64)
        common = np.gcd(d, h+offsets[inverse])
        divisors.update(map(int, common[common > 1]))
    assert len(divisors) == 43 and all(fmpz(p).is_prime() for p in divisors)
    ordinary = [p for p in small_primes(18000) if p > PRIMES[-1]][:43]
    mask = np.ones(len(ids), dtype=bool)
    for p in [*divisors, *ordinary]:
        mask &= h % p != -pow(2, -M, p) % p
    assert sha256(ids[mask].tobytes()).hexdigest() == \
        "ccf361c6c4e1c7168fe504dbd3a8cd57fa3ec4b3071eb83a0892a6e33db678d8"
    return ids[mask]


def prefix(limit):
    start = process_time()
    ids = screens()[-1]
    remaining = witness_ids(ids)
    blocks = list(order_blocks(limit))
    now = process_time()
    print("blocks, aggregate bits, seconds setup", len(blocks), multiply(blocks).bit_length(), now-start)
    labels = marked(blocks, M, ROWS, COLS)
    print("all positions meeting residual order condition, seconds", len(labels), process_time()-now)
    screened = set(map(int, ids))
    first = {}
    atoms = set()
    for (x, y), modulus in sorted(labels.items()):
        idx = x*SIDE+y
        if idx not in screened:
            continue
        h = ROWS[x]*COLS[y]
        common = gcd(modulus, 1+pow(2, M, modulus)*h)
        assert common > 1
        # The lcm retains full multiplicities for each t.
        for t in range(1, limit+1):
            a = pow(3, t, common)
            positive, negative = gcd(a-1, common), gcd(a+1, common)
            if positive != negative:
                # Check the two signed counts directly using just this t.
                for term, expected in ((3**t-1, positive), (3**t+1, negative)):
                    assert gcd(1+h*pow(2, M, term), term) == expected
                first[idx] = t, (positive-negative)//2, common
                break
        assert idx in first
        assert (1+h*pow(2, M, common)) % common == 0
        atoms.add(common)
    # Cross-check every position for every observed witness, with no polynomial calls.
    h = np.array(ROWS)[ids//SIDE]*np.array(COLS)[ids % SIDE]
    covered = np.zeros(len(ids), dtype=bool)
    for p in atoms:
        if p < 1 << 62:
            covered |= h % p == -pow(2, -M, p) % p
        else:
            covered |= h == -pow(2, -M, p) % p
    assert set(map(int, ids[covered])) == set(first)
    print("distinct gcds, largest, composite gcds", len(atoms), max(atoms),
          sorted(p for p in atoms if not fmpz(p).is_prime()))
    for t in (32, 64, 128, 256, 512):
        if t <= limit:
            seen = {idx for idx, (r, _, _) in first.items() if r <= t}
            print("limit, base exclusions, additional after follow-ups", t,
                  len(seen), len(seen.intersection(map(int, remaining))))
    final = remaining[~np.isin(remaining, list(first))]
    print("remaining, SHA-256", len(final), sha256(final.tobytes()).hexdigest())
    print("first by t (t, trace, witness, index)", sorted((*v, k) for k, v in first.items())[:4])
    print("witness primes above two million", [(idx, t, c, p) for idx, (t, c, p) in first.items()
                                             if p > 2_000_000 and fmpz(p).is_prime()])
    print("CPU seconds", process_time()-start)
    return first


def mask_after_controls(first, export):
    with TemporaryDirectory(prefix="trace-check-") as d:
        binary = Path(d)/"control"
        low = ["rtk", "proxy", "nice", "-n", "19"]
        run([*low, "clang++", "-std=c++17", "-O3", "grid_parallel_trace_control.cpp",
             "-o", binary], check=True)
        stream = check_output([*low, binary, "--ids"])
    ids = np.frombuffer(stream, dtype="<u4")
    assert sha256(stream).hexdigest() == "f99a6c6f314d13f36a22e7ed0a459d7e1d352f3e2f8d57a0eb639a0d017db766"
    extra = sorted(set(map(int, ids)).intersection(first))
    assert extra == [351920, 471157, 485630, 558132, 890164, 918526]
    print("uncovered by ordinary sieve", extra)
    for idx in extra:
        t, trace, prime = first[idx]
        x, y = divmod(idx, SIDE)
        assert prime > 2_000_000 and fmpz(prime).is_prime()
        assert pow(9, t, prime) == 1 and abs(trace)*2 == prime-1
        assert (1+pow(2, M, prime)*ROWS[x]*COLS[y]) % prime == 0
    mask = np.zeros(SIDE*SIDE, dtype=np.uint8)
    mask[ids] = 1
    mask[extra] = 0
    packed = np.packbits(mask, bitorder="little").tobytes()
    digest = sha256(packed).hexdigest()
    assert digest == "0a101e860496d4e33026acba2576076dbfbf2510da1f690c2a18e88e358a7f78"
    assert mask.sum() == 134733 and not mask[148*SIDE+116]
    print("total survivors, mask bytes, SHA-256", mask.sum(), len(packed), digest)
    output = Path("grid_parallel_traces.bits")
    if export and not output.exists():
        output.write_bytes(packed)
    if output.exists():
        assert output.read_bytes() == packed


def reduced():
    # Direct fixed-point counts of the actual signed permutation.
    for n in (17, 41, 65, 113, 161, 209, 257):
        for t in range(1, 65):
            a = pow(3, t, n)
            trace = 0
            for x in range(1, (n+1)//2):
                target = a*x % n
                trace += (target == x)-(target == n-x)
            assert 2*trace == gcd(a-1, n)-gcd(a+1, n)
            assert (trace != 0) == (gcd(9**t-1, n) > 1)
    # Use a fresh exponent for an exhaustive comparison on a smaller product grid.
    m = 58
    rows, cols = ROWS[:64], COLS[:64]
    blocks = list(order_blocks(96))
    found = marked(blocks, m, rows, cols)
    combined = int(multiply(blocks))
    individual = {(x, y) for x, u in enumerate(rows) for y, v in enumerate(cols)
                   if gcd(1+((u*v) << m), combined) > 1}
    assert set(found) == individual
    print("direct signed traces, grid checks, reduced hits", 7*64, len(rows)*len(cols), len(found))


def bound(d, free_bits=166_096_397):
    """Uniform probability on eligible positions in one free block of index bits."""
    z = d+64
    assert 69*z+200 < free_bits
    ln2 = arb(2).log()
    product_upper = mertens(z*ln2, 1)
    mu = (product_upper/3).log()
    rare = arb(2)**-63
    crt_error = 70*arb(2)**(69*z-free_bits)
    retained = 3/product_upper-mu**70/factorial(70)-crt_error-rare
    assert retained > 0
    p = 6/(free_bits*ln2*retained)
    success = 1-(1-p)**14
    median_lower = (arb("0.5").log()/(1-p).log()).ceil().unique_fmpz()
    print("D, free bits, retained floor, 14-draw cap, necessary attempts",
          d, free_bits, float(retained), float(success), int(median_lower))
    return success


def audit():
    scale = 166_096_410
    ln2 = arb(2).log()
    assert (scale+166_096_400)*ln2 > 100_000_000*arb(10).log()
    assert (scale+166_096_401)*ln2 < 100_000_001*arb(10).log()
    assert scale*(scale+3) < 2**55
    assert 4*scale*(scale+1) < 2**57
    assert 69*(2_300_000+64)+200 < 166_096_397
    assert 332_192_850 < 2**29
    for d in (18, 2*512+55, 3*512+57, 512+159, 3019+159,
              82*512+100, 82*3019+100, 1_000_000):
        bound(d)
    bound(3*512+57, free_bits=1_000_000)
    assert bound(2_252_304) < arb("0.5") < bound(2_252_305)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    parser = ArgumentParser()
    parser.add_argument("--export", action="store_true")
    args = parser.parse_args()
    audit()
    reduced()
    first = prefix(512)
    assert len(first) == 909 and min(v[0] for v in first.values()) == 14
    mask_after_controls(first, args.export)
