"""A short rejection suffix retains a long linear rank word."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, gcd, prod

import prime_norm_window_wheel_highfilter as law


G = 13
H = 483_584
V_BITS = 110_730_941
K = 2*V_BITS-law.prefix.M_BITS
N = law.line.W-law.prefix.S-K
M = 1856
ROUNDS = 1024
MU = D("2.34")
LN2 = law.line.LN2


def log2(x):
    return x.ln()/LN2


def bias(k, bits):
    # Use all integers below the cutoff as a crude bound on the prime count.
    rounding = (k+2)*D(2)**(25*(k+1)-bits)
    symmetric = MU**(k+1)/factorial(k+1)
    return law.GAIN_HI*(rounding+symmetric)


def levels():
    assert law.GAIN_HI.ln() < MU
    assert (N,K) == (110730916,1919)
    depth = bias(64,M)
    assert depth < D(2)**-160
    print("primary relative log2", f"{log2(depth):.6f}")
    for precision in (64, 120, 160):
        cells = []
        for k in range(24,81,8):
            target = D(2)**-precision
            if bias(k,4096) > target:
                continue
            lo, hi = 0, 4096
            while hi-lo > 1:
                mid = (lo+hi)//2
                if bias(k,mid) <= target:
                    hi = mid
                else:
                    lo = mid
            assert bias(k,lo) > target >= bias(k,hi)
            cells.append((hi,k))
        print("target, best bits and order", precision, min(cells))
    for rounds in (256,512,1024):
        print("rounds", rounds, "panel union log2", f"{log2(G*H*miss(rounds)):.7f}",
              "grid union log2", f"{log2(512*law.line.N*miss(rounds)):.7f}")


def miss(rounds):
    return (1-(1-D(2)**-160)/law.GAIN_HI)**rounds


def intervals():
    primes = (5,7,11,13)
    modulus = prod(primes)
    stats = Counter()
    for bits, shift in product((2,4,6,8),range(42)):
        length = 1 << bits
        step = 72*(1 << (8+shift%3))
        origin = 17+72*shift
        count = sum(gcd(origin+step*x,modulus) == 1 for x in range(length))
        exact, ideal, terms = 0, Q(0), 0
        for k in range(5):
            for subset in combinations(primes,k):
                d = prod(subset)
                residue = (-origin*pow(step,-1,d)) % d if d > 1 else 0
                hits = (length+d-1-residue)//d
                exact += (-1)**k*hits
                ideal += (-1)**k*Q(length,d)
                terms += 1
                stats["long periods"] += d > length
            assert (exact-count)*(-1)**k >= 0
            assert abs(exact-ideal) <= terms
            stats["wrong endpoint"] += (ideal-count)*(-1)**k < 0
            stats["cuts"] += 1
        assert exact == count
        stats["frozen residue"] += sum((gcd(17+step*x,modulus) == 1)
                                       != (gcd(origin+step*x,modulus) == 1)
                                       for x in range(length))
    assert stats["wrong endpoint"] and stats["frozen residue"]
    print("intervals",dict(stats))


def streams():
    stats = Counter()
    for first, second in ((0,1),(1,3),(2,6)):
        size, cut = 8, 2
        raw = range(size << cut)
        one = Counter()
        for a,b in product(raw,repeat=2):
            pair = []
            for i in (first,second):
                x = ((a+i*b) >> cut) % size
                pair.append(x if gcd(17+72*(i+16*x),35) == 1 else None)
            one[tuple(pair)] += 1
        dist = Counter({(None,None):1})
        for turn in range(3):
            new = Counter()
            for chosen, cnt in dist.items():
                for fresh, weight in one.items():
                    kept = tuple(x if x is not None else y for x,y in zip(chosen,fresh))
                    new[kept] += cnt*weight
            dist = new
            left, right = Counter(), Counter()
            for (x,y),count in dist.items():
                left[x] += count
                right[y] += count
            total = sum(dist.values())
            for x,y in product(left,right):
                assert total*dist[x,y] == left[x]*right[y]
                stats["joint"] += 1
            for marginal in (left,right):
                assert len({count for x,count in marginal.items() if x is not None}) == 1
                assert marginal[None] > 0
                assert marginal[None]*(size**(turn+1)) == total*(size-len(marginal)+1)**(turn+1)
                stats["streams"] += 1
    for draws in product(range(8),repeat=3):
        selected = next((x for x in draws if gcd(17+72*x,35)==1),None)
        for site in range(8):
            last = next((j for j,x in enumerate(draws) if x == site),None)
            match = (last is not None and gcd(17+72*site,35)==1
                     and all(gcd(17+72*x,35)>1 for x in draws[:last]))
            assert match == (site == selected)
            stats["late"] += match and last > 0
            stats["repeat"] += match and draws.count(site)>1
            stats["exhausted"] += selected is None
            stats["before veto"] += last is not None and not match and gcd(17+72*site,35)==1
    print("streams",dict(stats))


def tape_bytes(g, rounds=ROUNDS):
    panel = K+2*(N-M+18)+2*rounds*(M+18)
    return (law.prefix.S+g*panel+7)//8


def price(g,h):
    room, old, _ = law.costs(g,h)
    tape = tape_bytes(g)
    room += D(old-tape)*(D(1)/10**9+D(1)/law.line.TRANSPORT)
    return room,tape


def grid():
    lo = law.line.PL*law.GAIN_LO*(1-law.EPS)-D(2)**-240
    cap = 6*law.GAIN_HI*(1+law.EPS)/(N*LN2)
    debit = law.inputs(True)[2]+miss(ROUNDS)
    best = []
    for g in range(1,513):
        def chance(h):
            return law.floor_at(g,h,lo,lo*cap,debit)
        if chance(law.line.N) < D(".5"):
            assert chance(law.line.N-1) < chance(law.line.N)
            continue
        left, right = 0, law.line.N
        while right-left > 1:
            mid = (left+right)//2
            if chance(mid) >= D(".5"):
                right = mid
            else:
                left = mid
        assert chance(left) < D(".5") <= chance(right)
        room, tape = price(g,right)
        best.append((room/(g*right),g,right,room,tape,chance(left),chance(right)))
    assert best[0][1:3] == (G,H)
    for cell in (best[0],max(best)):
        cost,g,h,room,tape,before,after = cell
        print("cell",g,h,tape,"net",f"{before:.13f}",f"{after:.13f}",
              "room",f"{room:.6f}","s/rank",f"{cost:.10f}")
        print("trial list log2 cap",13+2*law.line.R-2*V_BITS-(N-M)+32,
              "+ log2",g,"full hit trials expected <=",g*(1 << 23)*ROUNDS)
    for bits in (law.M,M,0):
        b = (N-bits-136)//10
        print("suffix",bits,"affine",N-bits,"b",b,"log2 U",V_BITS-b,
              "ring",12*b+136)


if __name__ == "__main__":
    levels()
    intervals()
    streams()
    grid()

