"""Direct sieving on both Proth boards and the five-million progression."""

from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_size_t
from hashlib import sha256
from math import prod
from pathlib import Path
from resource import RLIMIT_CPU, getrlimit, setrlimit
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as g
import numpy as np

from prime_thirteen_hull_lift import BOUND, EXPONENT, coefficient
from prime_thirteen_junction import GAP, U, V
from prime_thirteen_magic_scan import BATCH, primes_between, product_levels, reduce_down, residues
from prime_thirteen_shared_power import COUNT, SITES

MIDDLE = 150_000_000
STOP = 200_000_000
FIRST = SITES[0]
BOARD = np.array([c*coefficient((x,a,b)) for c in (1,4) for a in range(14)
                  for b in range(13) for x in range(13)], dtype=np.int64)
# Digests from the independent odd-block replay. Stop before export on mismatch.
EXPECTED = {
    "primes": "b752c07bca8210352eecc17687c37b6973af3ad75a362a8c2e0067f33b232ba7",
    "grid": ("002903a490203b5dbe81c41caf5215c1a4a8c48f2331266321d52a22ad760c19",
             "60546a4c17de72ffe7dcb72f958dbf02bf4bc8776935963b87f4c8c58f1205a2"),
    "list": ("2b197478309791667dd6b9deabdfbaff052d7e70ccac54739910c0a4c6d54a16",
             "9c9cb28be69df3fea39c2b9d8361b19c351c4fdbf1d2f3ca438f826034f4f4da"),
}


def build(directory):
    source = Path(__file__).with_name("prime_thirteen_tail_rows.cpp")
    binary = Path(directory)/"rows.dylib"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-dynamiclib", str(source), "-o", str(binary)], check=True, timeout=30)
    collect = CDLL(str(binary)).collect_rows
    words = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=2, flags="C_CONTIGUOUS")
    collect.argtypes = [words, c_size_t, words, c_int]
    collect.restype = c_size_t
    return collect


def check_rows(collect):
    # Include both sides of a bucket boundary, duplicated keys, and p wrap.
    rows = []
    expected = []
    for j, step in enumerate((0, 1, 244, 255, 256, 262_144, 26_214_401, 100_000_006)):
        p = 100_000_007+j
        starts = (0, (12*step+12) % p)
        rows.append((p, *starts, step, step))
        for board, start in enumerate(starts):
            for a in range(14):
                for b in range(13):
                    x = (start-a*step-b*step) % p
                    if x < 13:
                        expected.append((p, 2366*board+13*(13*a+b)+x))
    inputs = np.array(rows, dtype=np.uint32)
    buf = np.empty((364*len(rows),2), dtype=np.uint32)
    for indexed in (0,1):
        size = collect(inputs, len(rows), buf, indexed)
        assert np.array_equal(buf[:size], expected)
    print("Synthetic boundary events", len(expected))


def prepare():
    wheel = g.primorial(BOUND)//6
    assert wheel.bit_length() == 144_251_800
    batches, trees = [], []
    for lo, hi in ((BOUND, MIDDLE), (MIDDLE, STOP)):
        band = primes_between(lo, hi)
        for j in range(0, len(band), BATCH):
            primes = band[j:j+BATCH]
            raw = primes.tolist()
            trees.append(product_levels([g.mpz(prod(raw[k:k+32])) for k in range(0,len(raw),32)]))
            batches.append(primes)
    tree = product_levels([t[-1][0] for t in trees])
    return batches, trees, reduce_down(wheel, tree)


def inputs(primes, tree, part):
    """One modular inverse gives both 13-column row origins and the list index."""
    raw = primes.tolist()
    pmod = residues(part, tree, raw)
    power = np.ones_like(primes)
    for bit in bin(EXPONENT)[2:]:
        power = power*power % primes
        if bit == "1":
            power = 2*power % primes
    slope = pmod*power % primes
    denominator = 4*GAP*slope % primes
    inv = np.fromiter((g.invert(n,p) for n,p in zip(denominator.tolist(),raw,strict=True)),
                      dtype=np.int64, count=len(raw))
    assert np.all(denominator*inv % primes == 1)
    shift = (FIRST % primes)*slope % primes
    low = ((-1-shift)*4 % primes)*inv % primes
    high = ((-1-4*shift) % primes)*inv % primes
    j = (GAP//6)*low % primes
    assert np.all((1 + ((FIRST+6*j) % primes)*slope) % primes == 0)
    selected = j < COUNT
    hits = np.column_stack((primes[selected], j[selected])).astype("<u4")
    table = np.column_stack((primes,low,high,U % primes,V % primes)).astype(np.uint32)
    return table, slope, hits


def scan(collect):
    started = process_time()
    batches, trees, parts = prepare()
    prep = process_time()-started
    prime_hash = sha256()
    lists, grids = [], []
    costs = np.zeros((2,2,2))
    common = prep
    out = np.empty((364*BATCH,2), dtype=np.uint32)
    alternative = np.empty_like(out)
    print("Prepared", len(batches), sum(map(len, batches)), "in", prep)
    for j, (p,tree,part) in enumerate(zip(batches,trees,parts,strict=True)):
        start = process_time()
        prime_hash.update(p.astype("<u4"))
        data, slope, hits = inputs(p,tree,part)
        lists.append(hits)
        common += process_time()-start
        sizes = [0,0]
        band, order = int(p[0]>MIDDLE), j%2
        for arm in (order,1-order):
            target = (out,alternative)[arm]
            start = process_time()
            sizes[arm] = collect(data,len(p),target,arm)
            costs[band,order,arm] += process_time()-start
        start = process_time()
        assert sizes[0] == sizes[1] and np.array_equal(out[:sizes[0]],alternative[:sizes[1]])
        grid = out[:sizes[0]].copy()
        q = grid[:,0].astype(np.int64)
        coeff = BOARD[grid[:,1]] % q
        assert np.all((1+coeff*slope[np.searchsorted(p,q)]) % q == 0)
        grids.append(grid)
        common += process_time()-start
    print("Prime digest", prime_hash.hexdigest())
    assert prime_hash.hexdigest() == EXPECTED["primes"]
    start = process_time()
    grid = np.concatenate(grids)
    series = np.concatenate(lists)
    least_grid = summarize("grid",grid,len(BOARD))
    least_list = summarize("list",series,COUNT)
    intersection = np.flatnonzero((BOARD >= FIRST) & (BOARD < FIRST+6*COUNT)
                                   & ((BOARD-FIRST) % 6 == 0))
    assert intersection.tolist() == list(range(13))
    shared = [(int(q),int(i)) for q,i in least_grid if i < 13]
    lookup = dict(zip(least_list[:,1].tolist(), least_list[:,0].tolist(), strict=True))
    assert shared == [(lookup[5005*i],i) for i in range(13) if 5005*i in lookup]
    print("Shared hits", shared, "unique composite count", len(least_grid)+len(least_list)-len(shared))
    effective = COUNT-len(least_list)
    for old in (4_865_910,4_915_061):
        quota = (old*effective+COUNT-1)//COUNT
        assert COUNT*(quota-1) < old*effective <= COUNT*quota
        print("Old, new, saved, fraction",old,quota,old-quota,1-quota/old)
    common += process_time()-start
    print("Common cost",common,"grid times [band, order, implementation]",costs.tolist())
    total = common+costs.sum(axis=(0,1))
    print("Complete costs and fractional saving",total.tolist(),1-total[1]/total[0])
    return grid,series


def summarize(name, events, count):
    assert np.all(events[:,1] < count)
    assert np.all(events[1:,0] >= events[:-1,0])
    same = events[1:,0] == events[:-1,0]
    assert np.all(events[1:,1][same] > events[:-1,1][same])
    _, first, counts = np.unique(events[:,1],return_index=True,return_counts=True)
    least = events[first]
    print(name, "events, distinct, live",len(events),len(least),count-len(least))
    print("Early, frequency",int((least[:,0] <= MIDDLE).sum()),np.bincount(counts).tolist())
    digests = (sha256(events).hexdigest(),sha256(least).hexdigest())
    print(name, *digests)
    assert digests == EXPECTED[name]
    if name == "grid":
        print("By copy",np.bincount(least[:,1]//2366).tolist())
        print("First hit",events[0].tolist(),int(BOARD[events[0,1]]))
    return least


def main():
    parser = ArgumentParser()
    parser.add_argument("--save",action="store_true",help="Save verified strike pairs for future scans")
    args = parser.parse_args()
    setrlimit(RLIMIT_CPU,(60,getrlimit(RLIMIT_CPU)[1]))
    assert GAP == 30030 and sorted(BOARD.tolist()) == SITES and 4*STOP**2 < 2**63
    with TemporaryDirectory() as directory:
        collect = build(directory)
        check_rows(collect)
        grid,series = scan(collect)
    if args.save:
        path = Path(__file__).with_name("prime_thirteen_tail_hits.npz")
        with TemporaryDirectory(dir=path.parent) as directory:
            staged = Path(directory)/path.name
            np.savez_compressed(staged,grid=grid,series=series)
            with np.load(staged,allow_pickle=False) as check:
                assert np.array_equal(check["grid"],grid) and np.array_equal(check["series"],series)
            staged.replace(path)


if __name__ == "__main__":
    main()
