"""Verify the next sieve band and construct collisions for every remaining index.

Replay with nice -n 19 python3 -B verify.py. NumPy and clang++ are required.
factors.u32le is sorted (j, prime divisor) little-endian unsigned 32-bit pairs.
"""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pool import A, COUNT, M, MASK, REPORT, check, primes

FACTORS = HERE/"factors.u32le"
RESULT = HERE/"result.json"
DEPTH = 24


def digest(data):
    return sha256(data).hexdigest()


def native():
    check(sys.byteorder == "little", "native record endianness")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"factors"
        subprocess.run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        str(HERE/"factors.cpp"), "-o", binary], check=True, timeout=30)
        result = subprocess.run([binary, MASK], capture_output=True, check=True, timeout=60)
    return int(result.stderr), result.stdout


def power(x, n, q):
    y = 1
    while n:
        if n & 1:
            y = y*x%q
        x = x*x%q
        n >>= 1
    return y


def independent(kept):
    """Odd segmented sieve. Use inverse powers rather than inverting the step."""
    start = COUNT+1
    flags = np.ones(COUNT//2, dtype=bool)
    for p in primes(isqrt(2*COUNT)):
        if p != 2:
            flags[(-start*pow(2,-1,p))%p::p] = False
    found = []
    chunk = 1<<19
    for i in range(0, len(flags), chunk):
        q = start + 2*(i + np.flatnonzero(flags[i:i+chunk]))
        inv5 = (np.array([0,4,2,3,1])[q%5]*q + 1)//5
        inv6 = (np.where(q%6 == 1, 5, 1)*q + 1)//6
        check(np.all(inv5*5%q == 1) and np.all(inv6*6%q == 1), "bad inverses")
        # 2^(-m)5^(-24) = -(6j+1) modulo q. Products fit signed 64-bit.
        j = -(1+power((q+1)//2, M, q)*power(inv5, 24, q)%q)*inv6%q
        valid = j < COUNT
        j, q = j[valid], q[valid]
        keep = ((kept[j//8]>>(j%8))&1) == 1
        found.append(np.column_stack((j[keep], q[keep])))
    pairs = np.concatenate(found)
    ordered = pairs[np.lexsort((pairs[:,1], pairs[:,0]))]
    return int(flags.sum()), ordered


def differences(c):
    """For 1..L choose two ordered pairs per distance with distinct endpoints."""
    gap = int(np.diff(c).max())
    length = max(int(c[0]), COUNT-1-int(c[-1]), (gap+1)//2)
    counts = np.zeros(length+1, dtype=np.int64)
    pairs = np.full((length+1,2,2), -1, dtype=np.int64)
    for k in range(1, DEPTH+1):
        delta = c[k:]-c[:-k]
        keep = np.flatnonzero(delta<=length)
        counts += np.bincount(delta[keep], minlength=length+1)
        # For fixed k, different starts also have different ends.
        lo = np.full(length+1, len(c), dtype=np.int64)
        hi = np.full(length+1, -1, dtype=np.int64)
        np.minimum.at(lo, delta[keep], keep)
        np.maximum.at(hi, delta[keep], keep)
        valid = (lo<hi) & (pairs[:,0,0]<0)
        for rank, indices in enumerate((lo,hi)):
            pairs[valid,rank,0] = c[indices[valid]]
            pairs[valid,rank,1] = c[indices[valid]+k]
    check(np.all(pairs[1:]>=0) and np.all(pairs[1:,0,:] < pairs[1:,1,:]), "missing backups")
    check(np.all(pairs[1:,:,1]-pairs[1:,:,0] == np.arange(1,length+1)[:,None]), "wrong shifts")
    return pairs, dict(max_gap=gap, radius=length, max_rank_difference=DEPTH,
                       minimum_pairs=int(counts[1:].min()), minimum_at=int(counts[1:].argmin()+1),
                       count_sha256=digest(counts.astype("<u4").tobytes()))


def verify_every_index(remaining, c, pairs):
    """For each unresolved j, check j+b=a+h with a,b,h distinct members of C."""
    hsh = sha256()
    count = 0
    example = None
    backups = 0
    chunk = 1<<16
    for block in range(0, len(remaining), chunk):
        bits = np.unpackbits(remaining[block:block+chunk], bitorder="little")
        j = 8*block+np.flatnonzero(bits)
        if not len(j):
            continue
        idx = np.searchsorted(c, j)
        left, right = c[np.maximum(0,idx-1)], c[np.minimum(idx,len(c)-1)]
        a = np.where(abs(j-left) <= abs(j-right),left,right)
        d = j-a
        check(np.all(d!=0) and np.max(abs(d)) < len(pairs), "uncovered distance")
        # A negative d exchanges the high and low endpoints.
        sign = (d<0).astype(np.int64)
        second = (pairs[abs(d),0,1-sign] == a).astype(np.int64)
        backups += int(second.sum())
        b = pairs[abs(d),second,sign]
        h = pairs[abs(d),second,1-sign]
        check(np.all(j+b == a+h) and np.all(h!=a) and np.all(j!=b) and np.all(j!=h)
              and np.all(j!=a) and np.all(b!=a) and np.all(b!=h), "invalid pair")
        # Membership follows by construction from C. Check it again directly.
        for indices in (a,b,h):
            check(np.all(c[np.searchsorted(c,indices)] == indices), "missing factor")
        check(np.all((6*j+1)<A), "invisible prime")
        records = np.column_stack((j,b,a,h)).astype("<u4")
        hsh.update(records.tobytes())
        count += len(j)
        if example is None:
            example = list(map(int,records[0]))
    return dict(total=count, backup_count=backups, example_j_b_a_h=example,
                witness_u32le_sha256=hsh.hexdigest())


def audit():
    check((A,COUNT,M) == (5**24,1<<27,332192752), "changed Proth progression")
    parent = json.loads(REPORT.read_bytes())["native"]
    kept = np.frombuffer(MASK.read_bytes()[COUNT//8:],np.uint8)
    check(digest(kept) == parent["kept_sha256"], "invalid survivor bitmap")
    native_count, records = native()
    prime_count, pairs = independent(kept)
    check(prime_count == native_count and records == pairs.astype("<u4").tobytes(),
          "independent sieve differs")
    # Direct modular substitution for every recorded factor.
    check(all((1+(6*int(j)+1)*A*pow(2,M,int(q)))%int(q) == 0 for j,q in pairs),
          "invalid factor")
    c = np.unique(pairs[:,0])
    remaining = kept.copy()
    np.bitwise_and.at(remaining, c//8, np.bitwise_not((1<<(c%8)).astype(np.uint8)))
    witnesses, bounds = differences(c)
    collisions = verify_every_index(remaining,c,witnesses)
    check(len(c)+collisions["total"] == parent["kept"], "incomplete classification")
    sample = collisions["example_j_b_a_h"]
    mod = A*A
    values = [(1+(6*j+1)*A*pow(2,M,mod))%mod for j in sample]
    check(values[0]!=1 and values[0]*values[1]%mod == values[2]*values[3]%mod,
          "example projection failed")
    collisions["example_factors_b_a_h"] = [int(pairs[np.searchsorted(pairs[:,0],j),1])
                                            for j in sample[1:]]
    collisions["example_common_product_mod_A2"] = values[0]*values[1]%mod
    report = dict(parent_sha256=digest(kept), primes=prime_count,
                  strict_bounds=[COUNT,2*COUNT], factor_records=len(pairs),
                  factors_sha256=digest(records), composite_indices=len(c),
                  indices_sha256=digest(c.astype("<u4").tobytes()),
                  first=int(c[0]), last=int(c[-1]), remaining_bitmap_sha256=digest(remaining),
                  differences=bounds, collisions=collisions)
    return report, records


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    report, records = audit()
    if sys.argv[1:]:
        check(not RESULT.exists() and not FACTORS.exists(), "already recorded")
        with FACTORS.open("xb") as out:
            out.write(records)
        with RESULT.open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    check(json.loads(RESULT.read_bytes()) == report and FACTORS.read_bytes()==records,
          "saved results differ")
    print(json.dumps(report,indent=2))
