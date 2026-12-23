"""An exact search grid whose rows and columns share their entire trial powers."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, exp, expm1, gcd, isqrt, lcm, log
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_census import YEAR, checked_ms
from grid_strip_holdout import small_primes

D = 1 << 22
H = 40
LOW = 794_931
HIGH = 1 << 20
MASK = Path(__file__).with_suffix(".bits")
MASK_HASH = "f51c8969c6c7ee44f3c243789aabb8ad2139aa49fecbc21c9f75d40e3c98988e"
WITNESS_HASH = "573eeac9f1d88d6871b6c26f1e0b7aeed3e272d03067863a112284918a359016"


def menu(group):
    """Make a multiplication schedule, removing a largest generator at each edge."""
    vals = [1]
    for p in group:
        i = 0
        while i < len(vals):
            if vals[i]*p < HIGH:
                vals.append(vals[i]*p)
            i += 1
    labels = sorted(v for v in vals if v >= LOW)
    assert len(labels) == len(set(labels)) and 15**5 < LOW < HIGH == 16**5
    positions = {p: i for i, p in enumerate(group)}
    products = []

    def visit(n):
        if n not in positions:
            p = next(p for p in reversed(group) if n % p == 0)
            other = visit(n//p)
            positions[n] = len(positions)
            products.append((positions[p], other))
        return positions[n]

    leaves = [visit(v) for v in labels]
    check = list(group)
    for i, j in products:
        check.append(check[i]*check[j])
    assert [check[i] for i in leaves] == labels
    lines = [f"{len(group)} {len(products)} {len(leaves)}", " ".join(map(str, group))]
    lines.extend(f"{i} {j}" for i, j in products)
    lines.append(" ".join(map(str, leaves)))
    print("Generators, products, menu size, ends", len(group), len(products), len(leaves),
          labels[0], labels[-1])
    return np.array(labels, dtype=np.int64), "\n".join(lines)+"\n"


def setup():
    primes = list(small_primes(2039))[2:]
    left, right = [], []
    for j, p in enumerate(primes):
        (left, right)[(j ^ (j//2)) % 2].append(p)
    rows, a = menu(left)
    cols, b = menu(right)
    assert (len(rows), len(cols)) == (3235, 3001)
    u, v = lcm(*rows.tolist()), lcm(*cols.tolist())
    assert gcd(u, v) == 1 and gcd(6, u*v) == 1
    for i, digits in [(0, 100_000_132), (-1, 101_008_544)]:
        base = int(rows[i]*cols[i]) << H
        assert 1 << (2*H-1) < base < 1 << (2*H)
        decimal = D*arb(base).log()/arb(10).log()
        assert digits-1 < decimal < digits-0.01
        print("Radix, digits", base, digits)
    return rows, cols, a+b


def eligible(bits):
    """Sieve indices of primes 1+2Dj below 2^bits."""
    assert 28 <= bits <= 46
    flags = np.ones((1 << bits)//(2*D), bool)
    flags[0] = False
    for p in small_primes(isqrt(1 << bits)):
        if p > 2:
            flags[-pow(2*D, -1, p) % p::p] = False
    result = (2*D*np.flatnonzero(flags)+1).tolist()
    assert result[0] == 167772161 and all(fmpz(q).is_prime() for q in result)
    return result


def compile_native(source, binary, sanitize=False):
    inc = check_output(["rtk", "proxy", "pkg-config", "--variable=includedir", "gmpxx"],
                       text=True).strip()
    libs = check_output(["rtk", "proxy", "pkg-config", "--libs", "gmpxx"], text=True).split()
    flags = ["-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"] if sanitize else ["-O3"]
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic",
         "-Werror", *flags, "-isystem", inc, source, *libs, "-o", binary], check=True)


def sieve(data, primes):
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"menu"
        compile_native(Path(__file__).with_suffix(".cpp"), binary)
        source = data+"\n".join(map(str, primes))+"\n"
        raw = check_output([binary], input=source.encode())
    return np.frombuffer(raw, np.uint32)


def survivors():
    bits = MASK.read_bytes()
    if sha256(bits).hexdigest() != MASK_HASH:
        raise ValueError("Saved 45-bit screen differs from the verified screen")
    flags = np.unpackbits(np.frombuffer(bits, np.uint8), bitorder="little")
    assert flags[0] and flags.sum() == 6_083_422 and not flags[9_708_235:].any()
    return flags[:9_708_235].astype(bool).reshape(3235, 3001)


def archive_check(rows, cols, primes, witness):
    """Find identical bases in the four-axis ledger and compare first divisors."""
    folder = MASK.parents[2]/"quartets"
    archive = json.loads((folder/"through44-summary.json").read_bytes())["result"]
    assert archive["exclusive_bound"] == 1 << 44 and archive["L"] == D
    data = gzip.decompress((folder/"through44-factors.u32le.gz").read_bytes())
    assert sha256(data).hexdigest() == archive["factor_sha256"]
    factors = np.frombuffer(data, "<u4")
    axes = archive["axes"]
    # Each axis has at least ten factors of two. Their total must equal 40.
    assert all(x % 1024 == 0 for x in axes)
    selected = [i for i, x in enumerate(axes) if x % 2048 == 1024]
    pairs = {axes[i]*axes[j] >> 20: (i, j) for i, j in combinations(selected, 2)}
    left = [(u, pairs[x]) for u, x in enumerate(rows) if x in pairs]
    right = [(v, pairs[y]) for v, y in enumerate(cols) if y in pairs]
    assert len(left) == len(right) == 36
    rejected = 0
    for u, a in left:
        for v, b in right:
            i, j, k, l = sorted(a+b)
            assert i < j < k < l
            assert axes[i]*axes[j]*axes[k]*axes[l] == int(rows[u]*cols[v]) << H
            rank = comb(l, 4)+comb(k, 3)+comb(j, 2)+i
            index = int(witness[u*len(cols)+v])
            q = primes[index-1] if index else 0
            expected = int(factors[rank])
            assert expected == (q//(2*D) if q < 1 << 44 else 0)
            rejected += bool(expected)
    assert rejected == 477
    print("Archived overlap, matching first divisors, matching passes", len(left)*len(right),
          rejected, len(left)*len(right)-rejected)


def rebuild(rows, cols, data, live):
    primes = eligible(45)
    assert len(primes) == 277_853
    witness = sieve(data, primes)
    assert len(witness) == len(rows)*len(cols)
    assert sha256(witness.astype("<u4", copy=False)).hexdigest() == WITNESS_HASH
    assert np.array_equal(witness == 0, live.ravel())
    for level, count in [(40, 6_844_345), (44, 6_220_893), (45, 6_083_422)]:
        cutoff = int(np.searchsorted(primes, 1 << level))
        assert live.sum()+np.count_nonzero(witness > cutoff) == count
        print("Depth, trial primes, survivors", level, cutoff, count)
    archive_check(rows, cols, primes, witness)
    for i in (0, len(rows)//2, len(rows)-1):
        j = int(np.flatnonzero(live[i])[-1 if i else 0])
        base = int(rows[i]*cols[j]) << H
        assert all(powmod(base, D, q) != q-1 for q in primes)
        print("GMP all-primes check at row, column", i, j)


def reduced_rates(rows, cols):
    """Use disjoint unscreened cells for two cheaper Proth experiments."""
    rng = np.random.default_rng(20261219)
    ids = rng.choice(len(rows)*len(cols), size=(2, 32_768), replace=False)
    for degree, cells in zip((8, 16), ids):
        i, j = np.divmod(cells, len(cols))
        products = rows[i]*cols[j]
        live = np.ones(len(cells), bool)
        for q in small_primes(1 << 16):
            if (q-1) % (2*degree):
                continue
            # These primes are small enough for ordinary signed 64-bit products.
            x = (products % q)*pow(2, H, q) % q
            for _ in range(degree.bit_length()-1):
                x = x*x % q
            live &= x != q-1
        prime_count = 0
        for t in products[live]:
            n = (int(t) << H)**degree+1
            assert n % 12 == 5 and 1 << (2*H*degree) > n
            if powmod(3, (n-1)//2, n) == n-1:
                assert pow(3, (n-1)//2, n) == n-1
                prime_count += 1
        p = exp(float(arb.const_euler()))*16/(degree*(H+np.log2(products[live])))
        print("Reduced degree, passes, primes, modeled mean, independent SD", degree,
              live.sum(), prime_count, p.sum(), np.sqrt((p*(1-p)).sum()))


def schedule(rows, cols, live):
    """Price the shortest-first prefix at the borrowed per-update GPU rate."""
    products = np.concatenate([x*cols[keep] for x, keep in zip(rows, live)])
    products.sort()
    assert np.all(products[1:] > products[:-1])
    scale = exp(float(arb.const_euler()))*45
    seconds = checked_ms()["checked_ms"]/1000
    hazard = 0.0
    steps = 0
    # Limit memory when summing the actual costs of millions of cells.
    for start in range(0, len(products), 100_000):
        chunk = products[start:start+100_000]
        lengths = D*(H+np.log2(chunk))
        updates = np.floor(lengths).astype(np.int64)-1
        for i in np.flatnonzero(abs(lengths-np.rint(lengths)) < 1e-6):
            exact = D*arb(int(chunk[i]) << H).log()/arb(2).log()
            updates[i] = int(exact.floor().unique_fmpz())-1
        cumulative = hazard+np.cumsum(-np.log1p(-scale/lengths))
        if not start:
            assert updates[0] == 332_193_245
            assert updates[:14].sum()*seconds <= YEAR < updates[:15].sum()*seconds
            print("First step count, modeled 14-test probability", updates[0], -expm1(-cumulative[13]))
        if cumulative[-1] >= log(2):
            i = int(cumulative.searchsorted(log(2)))
            assert (cumulative[i-1] if i else hazard) < log(2) <= cumulative[i]
            tests = start+i+1
            steps += int(updates[:i+1].sum())
            assert (tests, steps) == (2_882_708, 960_882_895_361_010)
            print("50% tests, updates, borrowed T4 years", tests, steps, steps*seconds/YEAR)
            print("One-year budget in s/test and ns/update", YEAR/tests, YEAR*1e9/steps)
            return
        steps += int(updates.sum())
        hazard = float(cumulative[-1])
    raise AssertionError("The modeled schedule ran out of candidates")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="recheck all 45-bit trials and divisors")
    parser.add_argument("--grid", action="store_true", help="replay the viewer and the next 16,384 rows")
    parser.add_argument("--rates", action="store_true", help="check the density model at degrees 8 and 16")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.threads = 1
    rows, cols, data = setup()
    live = survivors()
    print("Total, rejected, survived", live.size, live.size-live.sum(), live.sum())
    if args.rebuild:
        rebuild(rows, cols, data, live)
    schedule(rows, cols, live)
    if args.rates:
        reduced_rates(rows, cols)
    if args.grid:
        from grid_heritage_shift import viewer_sample

        fresh, deeper, hits = viewer_sample(278_529)
        assert (fresh.eligible, fresh.picks, fresh.positives, fresh.hits) == (
            165_502, 84_868, 84_873, 43_366)
        assert (deeper, hits) == (140_018, 51_338)


if __name__ == "__main__":
    main()
