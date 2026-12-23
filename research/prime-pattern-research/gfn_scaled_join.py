"""Compare full-width, inversion-free shared GFN screening with integer arithmetic."""

from collections import defaultdict
from ctypes import CDLL, POINTER, c_uint32, c_uint64
from itertools import chain
from math import gcd
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from flint import fmpz
import gfn_clipped
import gfn_rectangle
from gfn_bases import L


RADIX = 1 << 87
MASK = (1 << 64)-1
SEED = 20261221459


def build(folder):
    source = Path(__file__).with_suffix(".cpp")
    library = Path(folder)/"join.so"
    subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", str(source), "-o", library], check=True, timeout=20)
    lib = CDLL(str(library))
    for fun, count in ((lib.products, 1), (lib.keys, 3)):
        fun.argtypes = [c_uint64]+[c_uint32]*count+[POINTER(c_uint64)]*2
        fun.restype = None
    return lib


def run(fun, args, data, count):
    words = [word for value in data for word in (value & MASK, value >> 64)]
    src = (c_uint64*len(words))(*words)
    out = (c_uint64*(2*count))()
    fun(*args, src, out)
    return [out[j]+(out[j+1] << 64) for j in range(0, 2*count, 2)]


def products(lib, k, rng):
    q = (k << 23)+1
    values = [0, 1, (1 << 29)-1, 1 << 29, (1 << 58)-1, 1 << 58, q-1, q, q+1, 2*q-1]
    pairs = [(x, y) for x in values for y in values]
    pairs += [(rng.randrange(2*q), rng.randrange(2*q)) for _ in range(16)]
    actual = run(lib.products, (k, len(pairs)), chain.from_iterable(pairs), len(pairs))
    inverse = pow(RADIX, -1, q)
    assert all(z == x*y*inverse % q for z, (x, y) in zip(actual, pairs, strict=True))
    return len(pairs)


def join(left, right):
    table = defaultdict(list)
    for j, value in enumerate(right):
        table[value].append(j)
    return [(i, j) for i, x in enumerate(left) for j in table.get(x, ())]


def check(lib, k, shift, left, right, full=False):
    q = (k << 23)+1
    m, n = len(left), len(right)
    data = run(lib.keys, (k, shift, m, n), [*left, *right], 1+2*(m+n))
    assert all(0 <= z < q for z in data)
    xs = [pow(x << shift, L, q) for x in left]
    ys = [pow(y, L, q) for y in right]
    prefix = [1]
    for value in ys:
        prefix.append(prefix[-1]*value % q)
    total = prefix[-1]
    assert data[0] == total*RADIX % q
    xkeys = data[2:1+2*m:2]
    ykeys = data[-1:2*m+1:-2]
    assert data[1:1+2*m:2] == [x*RADIX % q for x in xs]
    assert data[-2:2*m:-2] == [y*RADIX % q for y in ys]
    assert xkeys == [x*total*RADIX % q for x in xs]
    suffix = 1
    for j in reversed(range(n)):
        assert ykeys[j] == -prefix[j]*suffix*RADIX % q
        suffix = suffix*ys[j] % q
    provisional = join(xkeys, ykeys)
    actual = [(i, j) for i, j in provisional if pow((left[i]*right[j]) << shift, L, q) == q-1]
    if full:
        assert gcd(total, q) == 1
        exact = join(xs, [(-pow(y, -1, q)) % q for y in ys])
    else:
        exact = [(i, j) for i, x in enumerate(xs) for j, y in enumerate(ys) if x*y % q == q-1]
    assert actual == exact
    if gcd(total, q) == 1:
        assert provisional == exact
    return len(provisional), actual


def prime_control(lib, bits, shift):
    k = (1 << (bits-23))-1
    while not fmpz((k << 23)+1).is_prime():
        k -= 1
    q = (k << 23)+1
    assert q.bit_length() == bits
    base = 2
    while pow(base, (q-1)//2, q) != q-1:
        base += 1
    inverse = pow(1 << shift, -1, q)
    x = pow(base, k, q)*inverse % q
    left = [x, q-x, inverse]
    right = [1, q-1]
    provisional, hits = check(lib, k, shift, left, right)
    assert provisional == 4 and hits == [(0, 0), (0, 1), (1, 0), (1, 1)]
    return k, base


def main():
    rng = Random(SEED)
    positions = checked = keys = nonunits = positives = 0
    with TemporaryDirectory() as folder:
        lib = build(folder)
        for bits in range(73, 83):
            start, stop = 1 << (bits-24), 1 << (bits-23)
            ks = [*range(start, start+4), *range(stop-4, stop)]
            ks.extend(rng.sample(range(start+4, stop-4), 32))
            for k in ks:
                q = (k << 23)+1
                assert q.bit_length() == bits
                positions += 1
                checked += products(lib, k, rng)
                for shift in (44, 48):
                    left = [1, q-1, 409237, rng.randrange(1, q), rng.randrange(1, q)]
                    right = [1, q-1, 96509, 5, rng.randrange(1, q)]
                    check(lib, k, shift, left, right)
                    keys += len(left)+len(right)
                    nonunits += any(gcd(y, q) > 1 for y in right)
            for shift in (44, 48):
                k, base = prime_control(lib, bits, shift)
                positives += 4
                if (bits, shift) in ((76, 48), (77, 44)):
                    family = gfn_clipped if shift == 48 else gfn_rectangle
                    left, right = family.axes()
                    _, hits = check(lib, k, shift, left, right, full=True)
                    m, n = len(left), len(right)
                    print("Full bits, shift, k, base, m, n, matches, modular products",
                          bits, shift, k, base, m, n, len(hits), 23*(m+n)+3*n-5+m)
        k = 1 << 53
        k += (3-k) % 5
        q = (k << 23)+1
        assert q % 5 == 0
        for shift in (44, 48):
            x = pow(1 << shift, -1, q)
            count, hits = check(lib, k, shift, [x, q-x], [q//5, 5, 1])
            assert count >= 2 and hits == []
            print("False provisional hits, shift, q", count, shift, q)
        # A nonzero total can still be a zero divisor and cause a false key.
        p, c = 167_772_161, (1 << 49)+1
        q = p*c
        assert (q-1) % (2*L) == 0 and q % 3 == 0
        assert 0 < pow(c, L, q) < q and gcd(pow(c, L, q), q) > 1
        for shift in (44, 48):
            x = pow(3, 20, p)*pow(1 << shift, -1, p) % p
            assert pow(x << shift, L, p) == p-1
            count, hits = check(lib, q >> 23, shift, [x], [1, c])
            assert count == 1 and hits == []
            print("Nonzero nonunit false match, shift, q", count, shift, q)
        assert positions == 400 and positives == 80 and nonunits > 0
        print("Positions, products, regular axis keys, cases with nonunits, planted matches",
              positions, checked, keys, nonunits, positives)


if __name__ == "__main__":
    main()
