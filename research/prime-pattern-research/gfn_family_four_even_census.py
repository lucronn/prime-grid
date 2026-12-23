"""Replay the actual 82-seed screen on every new 36- and 40-bit prime."""
from argparse import ArgumentParser
from decimal import localcontext
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import PIPE, run
from sys import byteorder
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import ctx
from gmpy2 import jacobi

import gfn_family_four_even as even
import gfn_family_four_twist as family
import gfn_family_four_twist_host as host
from structure import progression_primes, strong_prime_check


START = 1 << 16
SEED = 20261223931
# Independent full-axis scan. Hash inputs are little endian, sorted by
# (t,i,j) for the raw hits and by z for the distinct live inventory.
REFERENCE = {
    36: ("eae162b1403153a030bafc088a32865aaf880af1f7875ad4a460735ece7ac2e1",
         "c693ea6e9c815b2be9125ae3c424e66086cb8a5831a1d1bc8459b4d46f00e9df",
         "15044d983872ec98f0d83a45479624d55de67b527f43afc3a44ff039ca390538",
         [4542689,482900,25427,907,22,2]),
    40: ("1f86e1c096d566171c868cf1f2ad6e4c365183fd71b2e26a7b7100ca4ef05ac3",
         "3c6e52a4cf562042bb11cd38148dbedd0f19de8c774ddb3228aeded5f9f932de",
         "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c",
         [4093353,861426,90453,6376,326,12,1]),
}


def screen(folder, primes):
    host.prepare(folder)
    graph, x, y = host.build_graph(folder, even=True)
    command = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
               "-fsanitize=undefined", "-fno-sanitize-recover=all", "-isystem", folder,
               Path(host.__file__).with_suffix(".cpp"), "-o", folder/"census"]
    run(command, check=True, timeout=45)
    payload = graph+"".join(f"{q>>24}\n" for q in primes).encode()
    start = perf_counter()
    result = run([folder/"census","--census"], input=payload, stdout=PIPE,
                 check=True, timeout=45)
    print("Instrumented graph join, confirmation and output wall", perf_counter()-start)
    return np.asarray(x,dtype="<u8"), np.asarray(y,dtype="<u8"), np.frombuffer(
        result.stdout, dtype="<u4").reshape(-1,3)


def sizes(live):
    low = (live & 127).astype(np.uint8)
    counts = np.bincount(low & -low, minlength=65)
    groups = [int(counts[1<<a]) for a in range(7)]
    assert sum(groups) == len(live)
    return groups


def census(folder):
    assert byteorder == "little" and family.STEP == 1<<24
    primes = [1+t*family.STEP for t in range(256,START) if strong_prime_check(1+t*family.STEP)]
    assert primes == [q for q in progression_primes(family.STEP,(1<<40)-1) if q>1<<32]
    initial = even.screen()
    before = sizes(initial)
    xs,ys,records = screen(folder,primes)
    counts = np.zeros(len(initial),dtype="<u2")
    assert len(primes)<1<<16
    digest = sha256()
    pos = checks = hits = struck = seen = 0
    for bits in (36,40):
        while seen<len(primes) and primes[seen] < 1<<bits:
            q = primes[seen]
            t, probes, count = map(int,records[pos])
            pos += 1
            assert q == 1+t*family.STEP and count<=probes<=len(xs)*len(ys)
            triples = records[pos:pos+count]
            pos += count
            checks += probes
            hits += count
            seen += 1
            assert len(triples)==count and (triples[:,0]==t).all()
            digest.update(triples)
            if not count:
                continue
            _,i,j = triples.T
            assert i.max()<len(xs) and j.max()<len(ys)
            keys = i*len(ys)+j
            assert (keys[1:]>keys[:-1]).all()
            z = np.unique(xs[i]*ys[j])
            # All actual strikes must satisfy the corrected sign.
            twist = pow(2,(q-1)//4,q)
            assert twist in (1,q-1)
            sign = (-1)**t*(1 if twist==1 else -1)
            assert all(jacobi(v,q)==sign for v in memoryview(z))
            assert pow(4*int(z[0])**4,family.N,q)==q-1
            idx = initial.searchsorted(z).clip(max=len(initial)-1)
            idx = idx[initial[idx]==z]
            counts[idx] += 1
            struck += len(idx)

        live = initial[counts==0]
        histogram = np.bincount(counts).tolist()
        assert sum(k*n for k,n in enumerate(histogram))==struck
        prime_hash = sha256(np.asarray(primes[:seen],dtype="<u8")).hexdigest()
        assert (prime_hash,digest.hexdigest(),sha256(live).hexdigest(),histogram)==REFERENCE[bits]
        print("Bits, primes, confirmations, raw hits, strikes, repeats",
              bits, seen, checks, hits, struck, struck-len(initial)+len(live))
        print("Multiplicity",histogram)
        family.describe("Live",live)
        survival = prod(1-1/(2*(q>>24)) for q in primes[:seen])
        after = sizes(live)
        error = [100*(n/(m*survival)-1) for n,m in zip(after,before,strict=True)]
        full_error = 100*(len(live)/(len(initial)*survival)-1)
        print("32/bits, product count, observed, relative percent",
              len(initial)*32/bits, len(initial)*survival, len(live), full_error)
        print("Groups, relative percent",after,[round(x,6) for x in error])
        assert abs(full_error)<1 and max(map(abs,error))<3
    assert seen==len(primes) and pos==len(records)
    return live


def main(folder, args):
    live = census(folder)
    even.census(live,depth=40)
    ranks = []
    hits = family.sample(live,seed=SEED,start=START,compatible_ranks=ranks)
    assert len(ranks)==hits
    rate = family.variance(max_twos=2*even.CAP,start=START)
    shortage = family.stock(hits,len(live),rate,start=START)
    assert shortage<=10
    packed = np.array(ranks,dtype="<u4")
    print("Compatible ranks SHA-256",sha256(packed).hexdigest())
    if args.live:
        live.tofile(args.live)
    if args.ranks:
        packed.tofile(args.ranks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable census checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--live",type=Path,help="Write sorted live products as little-endian uint64")
    parser.add_argument("--ranks",type=Path,help="Write compatible draw ranks as little-endian uint32")
    args = parser.parse_args()
    if args.live and args.ranks and args.live.resolve()==args.ranks.resolve():
        parser.error("Use distinct output paths")
    with TemporaryDirectory() as directory, ctx.workprec(224), localcontext() as context:
        context.prec = 60
        main(Path(directory),args)
