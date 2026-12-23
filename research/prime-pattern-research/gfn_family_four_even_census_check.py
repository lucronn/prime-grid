"""Independent powers, deduplication and sign sampling for the even 40-bit census."""

from argparse import ArgumentParser
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from sys import byteorder
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_power, is_prime, jacobi, powmod

from gfn_family_four_even_check import BLOCK, COUNT, DRAWS, N, STEP, geometry, price_digest
from structure import progression_primes


SEED = 20261223932
LIVE32 = "3fdc19bf4b7927b53421af9d65254d0ccd30dcb89cef7765118d4716ed17d129"


def eligible(xs, ys, lo, hi):
    # Keep sorted unique products before the sieve. GMP checks every odd part.
    values = np.multiply.outer(xs, ys).ravel()
    values.sort()
    keep = np.empty(len(values), dtype=bool)
    keep[0] = True
    np.not_equal(values[:-1], values[1:], out=keep[1:])
    values = values[keep]
    assert len(values) == 5_901_248
    lower, upper = values.searchsorted(np.array([lo, hi+1], dtype="<u8"))
    assert lower == 0 and len(values)-upper == 41
    values = values[:upper]
    allowed = np.fromiter((not is_power(z//(z & -z)) for z in memoryview(values)),
                          dtype=bool, count=len(values))
    assert len(values)-allowed.sum() == 480
    return values[allowed]


def progression():
    primes = progression_primes(STEP, (1<<40)-1)
    assert primes == [q for q in range(1+STEP, 1<<40, STEP) if fmpz(q).is_prime()]
    ts = [(q-1)//STEP for q in primes]
    assert STEP == 1<<24 and N == 1<<21 and bisect_left(ts,256) == 24
    return ts


def direct(xs, ys, ts):
    payload = " ".join(map(str, [*xs, *ys, *ts])).encode()
    with TemporaryDirectory(prefix="four-even-check-") as work:
        binary = Path(work)/"direct"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
            check=True, timeout=30)
        result = run([binary], input=payload, stdout=PIPE, check=True, timeout=45)
    hits = np.frombuffer(result.stdout, dtype="<u4").reshape(-1,3)
    assert (hits[:,1:] < COUNT).all()
    present = np.zeros(1<<16, dtype=bool)
    present[ts] = True
    assert present[hits[:,0]].all() and COUNT < 1<<12
    order = (hits[:,0].astype("<u8")<<24) | (hits[:,1]<<12) | hits[:,2]
    assert np.all(order[1:] > order[:-1])
    print("Whole-radix tests, additional direct probes", len(hits), len(ts))
    return hits


def positions(hits, xs, ys, values):
    # A repeated product counts just once per prime. Pack q's index t
    # alongside the product in a 56-bit integer, then project back to z.
    t, i, j = hits.T
    z = xs[i]*ys[j]
    assert int(z.max()) < 1<<40
    tagged = (t.astype("<u8")<<40) | z
    keys = np.unique(tagged)
    keys &= (1<<40)-1
    keys.sort()
    idx = values.searchsorted(keys)
    np.minimum(idx, len(values)-1, out=idx)
    return idx[values[idx] == keys]


def report(live, depth):
    digest = sha256(live).hexdigest()
    twos = (live & 127).astype(np.uint8)
    twos &= -twos
    sizes = [np.count_nonzero(twos == 1<<a) for a in range(7)]
    assert sum(sizes) == len(live)
    print("Live, endpoints, SHA-256", depth, len(live), live[0], live[-1], digest)
    print("Valuations 0 to 6", sizes)
    if depth == 32:
        assert len(live) == 5_051_947 and digest == LIVE32
    if depth == 40:
        groups = []
        for a in range(7):
            part = memoryview(live[twos == 1<<a])
            groups.append([(part[i], part[min(i+BLOCK,len(part))-1], min(BLOCK,len(part)-i))
                           for i in range(0,len(part),BLOCK)])
        price_digest(memoryview(live), groups)


def census():
    assert byteorder == "little"
    x, y, lo, hi = geometry()
    ts = progression()
    hits = direct(x, y, ts)
    xs, ys = np.array(x, dtype="<u8"), np.array(y, dtype="<u8")
    values = eligible(xs, ys, lo, hi)
    start = int(hits[:,0].searchsorted(256))
    assert start == 1_098_302
    killed = positions(hits[:start], xs, ys, values)
    assert len(killed) == 906_094
    keep = np.ones(len(values), dtype=bool)
    keep[killed] = False
    initial = values[keep]
    del killed, values, keep
    report(initial, 32)
    counts = np.zeros(len(initial), dtype="<u2")
    lower = start
    for depth in (36, 40):
        end = 1 << (depth-24)
        upper = int(hits[:,0].searchsorted(end))
        since32 = hits[start:upper]
        primes = [1+t*STEP for t in ts if 256<=t<end]
        print("Depth, prime count and <Q> digest", depth, len(primes),
              sha256(np.array(primes, dtype="<u8")).hexdigest())
        print("Full pair count and <III> digest", len(since32), sha256(since32).hexdigest())
        idx = positions(hits[lower:upper], xs, ys, initial)
        np.add.at(counts, idx, 1)
        lower = upper
        histogram = np.bincount(counts).tolist()
        strikes = sum(k*n for k,n in enumerate(histogram))
        removed = len(initial)-histogram[0]
        print("Distinct (q,z) on 32-live, removed, repeats, multiplicity histogram",
              strikes, removed, strikes-removed, histogram)
        live = initial[counts==0]
        assert len(live) == histogram[0]
        report(live, depth)
    assert lower == len(hits)
    return live


def mean_floor(hits, size):
    with ctx.workprec(192):
        def tail(k):
            return k-hits-hits*(arb(k)/hits).log()

        lo, hi = hits, 2*hits
        assert 0<hits<DRAWS and tail(hi)>=27
        while hi-lo>1:
            mid = (lo+hi)//2
            if tail(mid)>=27:
                hi = mid
            else:
                lo = mid
        assert tail(hi-1)<27<=tail(hi)
        loss = arb(45*hi*65536)/(DRAWS*65535)
        mean = size*(-loss).exp()
        floor = int(mean.floor().unique_fmpz())
        print("Sign hits, Chernoff upper, conditional mean at 85 bits, floor",
              hits, hi, mean.str(20), floor)
        return hi, floor


def sample(live, ranks_path=None):
    rng = Random(SEED)
    digest = sha256()
    accepted = probable = hits = missed = false = 0
    ranks = bytearray()
    assert STEP<<16 == 1<<40 and STEP<<61 == 1<<85 and DRAWS == 1<<20
    for _ in range(DRAWS):
        band = rng.randrange(16,61)
        base = 1<<band
        t = base+rng.getrandbits(band)
        if rng.randrange(t)>=base:
            continue
        accepted += 1
        q = 1+t*STEP
        if not is_prime(q):
            continue
        probable += 1
        rank = rng.randrange(len(live))
        z = live[rank]
        symbol = int(jacobi(z//(z & -z),q))
        twist = int(powmod(2, (q-1)//4, q))
        direct = int(powmod(4*z**4, N*t, q))
        assert direct in (1,q-1) and direct == symbol*twist % q
        wanted = 1-2*(t & 1)
        compatible = direct == wanted % q
        if compatible:
            ranks.extend(pack("<I",rank))
        hits += compatible
        missed += compatible and symbol!=wanted
        false += not compatible and symbol==wanted
        digest.update(pack("<QQ?",t,z,compatible))
    print("Seed, draws, accepted, probable, omitted-twist misses and false positives",
          SEED, DRAWS, accepted, probable, missed, false)
    print("Sign sample SHA-256", digest.hexdigest())
    result = mean_floor(hits,len(live))
    assert len(ranks) == 4*hits
    print("Compatible ranks SHA-256",sha256(ranks).hexdigest())
    if ranks_path is not None:
        ranks_path.write_bytes(ranks)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=Path, help="Write compatible zero-based ranks as <I")
    parser.add_argument("--live", type=Path, help="Write sorted 40-bit survivors as <Q")
    args = parser.parse_args()
    if args.live and args.ranks and args.live.resolve()==args.ranks.resolve():
        parser.error("Use different files for --ranks and --live")
    survivors = census()
    sample(memoryview(survivors),args.ranks)
    if args.live is not None:
        survivors.tofile(args.live)
