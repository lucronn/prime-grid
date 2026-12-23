"""Bounded clipped-list position arithmetic, memory and collision controls."""

from collections import Counter
from ctypes import CDLL, POINTER, c_uint32, c_uint64
from math import ceil, gcd, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

from gfn_bases import L
from gfn_clipped import SHIFT, axes
from gfn_scaled_join import MASK, RADIX, join
from gfn_seed_join import decompose, plan


TILE = 128
INTERNAL = 830
BASE = 164_871
PREVIOUS = 91_541


def build(folder, *, doubled=False):
    path = Path(folder)/"bounded.so"
    flags = ["-DGFN_DOUBLED"] if doubled else []
    subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    *flags, "-shared", "-fPIC", str(Path(__file__).with_suffix(".cpp")), "-o", path],
                   check=True, timeout=20)
    lib = CDLL(str(path))
    u, w = POINTER(c_uint32), POINTER(c_uint64)
    lib.bounded.argtypes = [c_uint64, u, u, w, w, u]
    lib.bounded.restype = c_uint32
    lib.controls.argtypes = [c_uint64]*3+[w]
    lib.controls.restype = None
    return lib


def schedule(left, right, *, doubled=False):
    inputs = left+right
    factors, _ = decompose(inputs, len(left))
    seeds, nodes, source = plan(inputs, factors, True)
    ends = list(source[seeds+2*nodes:])
    assert len(ends) == len(set(ends)) == len(inputs)
    terminal = set(ends)
    internal = {}
    codes = []
    outputs = {}
    values = []
    for i in range(seeds+nodes):
        if i < seeds:
            value = source[i]
            assert value < (1 << 17 if doubled else 65535)
            marker = 1 << 31 if doubled else 65535 << 16
            code = marker | value
        else:
            start = seeds+2*(i-seeds)
            x, y = source[start:start+2]
            assert x in internal and y in internal
            value = values[x]*values[y]
            code = internal[x] | (internal[y] << 16)
        values.append(value)
        if i in terminal:
            outputs[i] = code
        else:
            internal[i] = len(codes)
            codes.append(code)
    assert len(codes) == (1205 if doubled else INTERNAL)
    if doubled:
        assert codes[0] == (1 << 31) | 2
    assert [values[i] for i in ends] == inputs
    codes.extend(outputs[i] for i in ends)
    return (c_uint32*len(codes))(*codes), (c_uint32*len(inputs))(*inputs), seeds, nodes


def prime(bits, middle=False, *, doubled=False):
    step = 4*L if doubled else 2*L
    stop = (1 << bits)//step
    k = 3*stop//4 if middle else stop-1
    while not fmpz(k*step+1).is_prime():
        k += 1 if middle else -1
    assert (k*step+1).bit_length() == bits
    return k


def check(lib, k, program, left, right, expect_reject=False, *, params=None, tag=None, doubled=False):
    codes, inputs, seeds, nodes = program
    length, shift = (2*L, 8) if doubled else (L, SHIFT)
    q = 2*length*k+1
    m, n = len(left), len(right)
    keys = (c_uint64*(2*(m+n)))()
    stats = (c_uint64*6)()
    hits = (c_uint32*64)()
    if params is None:
        rc = lib.bounded(k, codes, inputs, keys, stats, hits)
    else:
        rc = lib.indexed_join(k, codes, inputs, keys, stats, hits, params)
    if expect_reject:
        assert rc == 1 and not fmpz(q).is_prime()
        return
    assert rc == 0
    got = [keys[2*i]+(keys[2*i+1] << 64) for i in range(m+n)]
    xs = [pow(x, length, q)*RADIX % q for x in left]
    ys = [(-pow(y << shift, -length, q))*RADIX % q for y in right]
    assert got == xs+ys
    true = join(xs, ys)
    assert sorted(hits[:stats[5]]) == [i*n+j for i, j in true]
    if params is not None:
        xs = list(map(tag, xs))
        ys = list(map(tag, ys))
    buckets = Counter(y % 1024 for y in ys)
    walked = sum(buckets[x % 1024] for x in xs)
    aliases = join([x % (1 << 30) for x in xs], [y % (1 << 30) for y in ys])
    batches = ceil(n/TILE)
    exponent = 2*k-1
    power = exponent.bit_length()+exponent.bit_count()-2
    calls = nodes+3*(n-batches)+batches*(power+2)
    if doubled:
        calls += 22*(seeds-1)+22+3+24*len(aliases)
    else:
        calls += 21*seeds+27+23*len(aliases)
    if params is not None:
        calls += k.bit_length()+k.bit_count()-2-4
    assert list(stats[1:]) == [calls, 2*nodes, walked, len(aliases), len(true)]
    assert stats[0] <= 32768 and calls*5 <= 3*BASE
    print("Bits, k, bytes, calls, saved %, vs previous %, chain, max, provisional, true",
          q.bit_length(), k, stats[0], calls, round(100*(1-calls/BASE), 4),
          round(100*(1-calls/PREVIOUS), 4), walked, max(buckets.values()), len(aliases), len(true))
    return calls


def controls(lib, k, params=None, *, doubled=False):
    length, shift = (2*L, 8) if doubled else (L, SHIFT)
    q = 2*length*k+1
    root = pow(3 if doubled else 13, k, q)*pow(1 << shift, -1, q) % q
    assert pow(root << shift, length, q) == q-1 and pow(1 << shift, length, q) != q-1
    stats = (c_uint64*6)()
    if params is None:
        lib.controls(k, root & MASK, root >> 64, stats)
    else:
        lib.indexed_controls(k, root & MASK, root >> 64, stats, params)
    assert list(stats[:4]) == [15, 2926, 2926, 0]
    assert not any(pow(i << shift, length, q) == q-1 for i in range(1, 2927))
    assert stats[4]+(stats[5] << 64) == pow(68299 if doubled else 63550, length, q)*RADIX % q
    print("Injected hit mask, chain, aliases, false confirmations", list(stats[:4]))
    # The 72-bit strike formula uses an unsafe uint32 intermediate at 77 bits.
    p = 8179
    k0 = ((1 << 54)-1) & ~8191
    z = (k0 % (1 << 32)) % p + (k0 >> 32)*((1 << 32) % p)
    assert z % p == k0 % p and (z % (1 << 32)) % p != k0 % p
    print("Strike k, prime, intermediate, actual, truncated", k0, p, z, k0 % p, (z % (1 << 32)) % p)


def main():
    left, right = axes()
    assert len(left) == 3700 and len(right) == 2926 and max(left+right)**4 < 1 << 64
    start = process_time()
    program = schedule(left, right)
    print("Setup CPU, code bytes, source bytes", process_time()-start, 4*len(program[0]), 4*len(program[1]))
    with TemporaryDirectory() as temp:
        lib = build(temp)
        ks = [prime(b) for b in (73, 76, 77, 78, 82)]+[prime(77, True)]
        for k in ks:
            check(lib, k, program, left, right)
        controls(lib, ks[2])
        product = prod(right)
        unit = ks[-1]+1
        while gcd(product, (unit << 23)+1) > 1 or fmpz((unit << 23)+1).is_prime():
            unit += 1
        bad = 6_755_399_441_055_753
        for k in (bad, unit):
            q = (k << 23)+1
            check(lib, k, program, left, right, True)
            print("Rejected composite k, gcd with y product", k, gcd(q, product))


if __name__ == "__main__":
    main()
