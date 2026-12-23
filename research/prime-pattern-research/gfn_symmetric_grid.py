"""A smooth triangular GFN inventory, shared inverse powers and exact 40-bit census."""

from collections import defaultdict
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_bounded_join as bounded
import gfn_doubled_order as grid
from gfn_position_gate import h
from structure import primes_through, progression_primes


LOW, HIGH = grid.LOW << 7, grid.HIGH << 7
L = grid.L
EXPECTED = {
    32: "f091706e6331a35a944eb63ab056e1195e9d9c442ff50a2dfcae0f66f4da2582",
    40: "e00498fb35812d1008ed800f0391aef710f96a728b7adf873ce6f4175f3cbf14",
}


def digest(values):
    return sha256(np.asarray(values, dtype="<u8").tobytes()).hexdigest()


def program(limit=None):
    """Build the axis with trial division, retaining repeated seed indices."""
    primes = primes_through(820)[2:]
    rows = {}
    for x in range(645581, 672811, 2):
        if x % 3 == 0:
            continue
        rest = x
        factors = []
        for p in primes:
            if p*p > rest:
                break
            while rest % p == 0:
                rest //= p
                factors.append(p)
        if rest > 5000:
            continue
        if rest > 1:
            factors.append(rest)
        if len(set(factors)) >= 2:
            assert prod(factors) == x
            rows[x] = factors
    assert len(rows) == 3782
    if limit is not None:
        subset = sorted(rows, key=lambda x: (rows[x][-1], x))[:limit]
        rows = {x: rows[x] for x in sorted(subset)}
    seeds = [2]+sorted(set(p for row in rows.values() for p in row))
    assert all(fmpz(p).is_prime() for p in seeds)
    index = {p: i for i, p in enumerate(seeds)}
    codes = [[index[p] for p in row] for row in rows.values()]
    axes = list(rows)
    assert len(axes) == (limit or 3782)
    if limit is None:
        assert len(seeds) == 668
    assert LOW <= axes[0]**2 < axes[-1]**2 <= HIGH
    print("Axis endpoints, size, seed count including 2, axis digest",
          axes[0], axes[-1], len(axes), len(seeds), digest(axes))
    return axes, seeds, codes


def primitive(axes):
    x = np.asarray(axes, dtype="<u8")
    values = np.empty(len(x)*(len(x)-1)//2, dtype="<u8")
    for j in range(1, len(x)):
        start = j*(j-1)//2
        values[start:start+j] = x[:j]*x[j]
    values.sort()
    print("Raw products", len(values), digest(values))
    unique = values[np.r_[True, values[1:] != values[:-1]]]
    del values
    print("Distinct", len(unique), digest(unique))
    assert 5**16 <= HIGH < 5**17
    keep = np.ones(len(unique), dtype=bool)
    for exponent in primes_through(16):
        first = int(mp.iroot(LOW-1, exponent)[0])+1
        last = int(mp.iroot(HIGH, exponent)[0])
        powers = np.arange(first, last+1, dtype="<u8")**exponent
        idx = np.minimum(unique.searchsorted(powers), len(unique)-1)
        keep[idx[unique[idx] == powers]] = False
    print("Excluded", unique[~keep].tolist())
    eligible = unique[keep]
    if len(axes) == 3782:
        assert len(eligible) == 7_075_932
        assert digest(eligible) == "c411259d31c835725b48bb4f51ae8306caa67df00dc21b08700db18481cf0b48"
    print("Primitive", len(eligible), digest(eligible))
    return eligible


def direct(axes, q):
    """Join against independent negative powers, preserving the triangular order."""
    table = defaultdict(list)
    for i, x in enumerate(axes):
        table[pow(x, L, q)].append(i)
    for j, y in enumerate(axes):
        target = -pow(2*y, -L, q) % q
        for i in table.get(target, ()):
            if i < j:
                yield j*len(axes)+i


def stream(axes, seeds, codes, primes):
    lines = [" ".join(map(str, seeds))]
    for x, row in zip(axes, codes, strict=True):
        lines.append(" ".join(map(str, [x, len(row), *row])))
    lines.extend(map(str, primes))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"symmetric"
        source = Path(__file__).with_suffix(".cpp")
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        f"-DGFN_AXES={len(axes)}", f"-DGFN_SEEDS={len(seeds)}",
                        "-isystem", "/opt/homebrew/include", str(source), "-o", binary],
                       check=True, timeout=20)
        start = monotonic()
        result = subprocess.run([binary], input="\n".join(lines).encode(),
                                stdout=subprocess.PIPE, check=True, timeout=20)
        print("Compiled join wall seconds", round(monotonic()-start, 5))
    return np.frombuffer(result.stdout, dtype="<u4")


def census(axes, seeds, codes, eligible):
    primes = progression_primes(2*L, 1 << 40)
    assert len(primes) == 4882 and primes[23] < 1 << 32 < primes[24]
    assert all(fmpz(q).is_prime() for q in primes)
    records = stream(axes, seeds, codes, primes)
    first = np.zeros(len(eligible), dtype="<u4")
    x = np.asarray(axes, dtype="<u8")
    offset = band_hits = 0
    for pos, q in enumerate(primes):
        end = offset+1+int(records[offset])
        hits = records[offset+1:end]
        assert end <= len(records) and np.all(hits[1:] > hits[:-1])
        if pos in (0, 23, 24, 2048, 4881):
            assert np.array_equal(hits, np.fromiter(direct(axes, q), dtype="<u4"))
        j, i = np.divmod(hits, len(axes))
        assert np.all(i < j) and np.all(j < len(axes))
        products = x[i]*x[j]
        indices = np.minimum(eligible.searchsorted(products), len(eligible)-1)
        indices = indices[eligible[indices] == products]
        first[indices[first[indices] == 0]] = q >> 24
        band_hits += len(hits)
        offset = end
        if pos in (23, 4881):
            depth = 32 if pos == 23 else 40
            live = eligible[first == 0]
            print("Bits, pair hits, live, endpoints, digest", depth, band_hits,
                  len(live), live[0], live[-1], digest(live))
            if len(axes) == 3782:
                assert digest(live) == EXPECTED[depth]
                assert len(live) >= (4_550_000 if depth == 32 else 3_700_000)
            band_hits = 0
            del live
    assert offset == len(records)
    print("First strike k SHA-256", sha256(first.tobytes()).hexdigest())
    return eligible[first == 0]


def invert(terms, k, q):
    """Check the tree root before decoding any inverse in that batch."""
    size = len(terms)
    tree = [1]*size+terms
    for i in reversed(range(1, size)):
        tree[i] = tree[2*i]*tree[2*i+1] % q
    inverse = pow(tree[1], 2*k-1, q)
    if tree[1]*inverse % q != 1:
        return None
    tree[1] = inverse
    for i in range(1, size):
        tree[2*i], tree[2*i+1] = tree[i]*tree[2*i+1] % q, tree[i]*tree[2*i] % q
    return tree[size:]


def pricing(axes, seeds, codes):
    starts = {row[0] for row in codes}
    products = sum(len(row)-1 for row in codes)
    batches = (len(seeds)+127)//128
    space = 12*(len(seeds)+len(starts)+256)+2048+4*len(axes)+1024
    assert space <= 32768 and len(axes) < 4095 and max(seeds[i] for i in starts) <= 820
    base = 18+22*(len(seeds)-1)+2*products+3*(len(seeds)-batches)+2*batches+len(starts)
    print("Products per side, scaled inverses, batches, workspace, base",
          products, len(starts), batches, space, base)
    positions = [bounded.prime(bits, doubled=True) for bits in (73, 76, 77, 78, 79, 82)]
    positions.append(bounded.prime(77, True, doubled=True))
    for k in positions:
        q = 2*L*k+1
        values = [pow(p, L, q) for p in seeds]
        assert pow(values[0], k, q) == 1
        left = [prod(values[i] for i in row) % q for row in codes]
        for start in range(0, len(values), 128):
            values[start:start+128] = invert(values[start:start+128], k, q)
        scaled = {i: -values[0]*values[i] % q for i in starts}
        right = [scaled[row[0]]*prod(values[i] for i in row[1:]) % q for row in codes]
        assert left == [pow(x, L, q) for x in axes]
        assert right == [-pow(2*y, -L, q) % q for y in axes]
        calls = base+h(k)+batches*h(2*k-1)
        previous = 75364-22*(714+424)-3*424+3+h(k)+20*h(2*k-1)
        assert 4*calls < 3*previous
        print("Bits, k, calls, previous and percent reduction",
              q.bit_length(), k, calls, previous, round(100*(1-calls/previous), 5))
    k = positions[-1]+1
    q = 2*L*k+1
    assert not fmpz(q).is_prime() and pow(2, L*k, q) != 1
    q = (1 << 80)-(1 << 40)+1
    k = q >> 24
    assert q == 2*L*k+1 and pow(2, L*k, q) == 1 and 97 in seeds and q % 97 == 0
    values = [pow(p, L, q) for p in seeds]
    assert invert(values[:128], k, q) is None
    unit = next((p, z) for p, z in zip(seeds, values, strict=True)
                if gcd(p, q) == 1 and invert([z], k, q) is None)
    print("Euler pseudoprime, nonunit, failing unit", q, 97, unit[0])
    return base, batches


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic and inventory checks")
    table = program()
    pricing(*table)
    census(*table, primitive(table[0]))
