"""Independent binomial sign replay and a local price sensitivity."""

from collections import Counter
from math import gcd
from random import Random
from time import process_time

from flint import fmpz

from prime_norm_window_wheel_binomialsign import S, all_pairs, insert, support


def rank_controls():
    for s in range(3, 13):
        a = 1 << s
        powers = [0]+[1 << k for k in range(s)]
        gaps = {hi-lo for hi in powers for lo in powers if hi > lo}
        pivots = {}
        for j in sorted(gaps):
            insert(pivots, support(a, j))
        assert len(pivots) == len(gaps)
        for j in sorted(gaps):
            insert(pivots, support(a, a-j))
        extra = sum(j > a//4 for j in gaps)
        assert len(pivots) == len(gaps) and extra == s-1
        assert all(2*j in gaps for j in gaps if j <= a//4)
        print("s, differences, ordinary, additional", s, len(gaps), len(gaps)-extra, extra)


def direct(y, n, stats):
    # Compare the last power with zero shift first, then each earlier shift.
    z = pow(y, 1 << (S-1), n)
    for j in [0]+[1 << i for i in range(S-2)]:
        t = pow(y, j, n)
        values = [z-t, z+t]
        if j:
            values.append(1+pow(y, 2*j, n))
        signs = [int(fmpz(x).jacobi(n)) for x in values]
        stats["symbols"] += len(values)
        if 0 in signs:
            if any(1 < gcd(int(x), int(n)) < n for x in values):
                stats["gcd"] += 1
                return True
        elif signs.count(-1) % 2:
            stats["sign"] += 1
            return True
    return False


def individual():
    primes = [p for p in range(2, 1025) if fmpz(p).is_prime()]
    stats = Counter()
    survivors = []
    for r in range(20, 64):
        for u in range(3, 226, 6):
            n = (1 << (2*r))+(u << r)+1
            if u == 123 and r % 5 == 0:
                assert n % ((1 << (2*r//5))+(3 << (r//5))+1) == 0
                continue
            if any(n % p == 0 for p in primes):
                continue
            prime = bool(fmpz(n).is_prime())
            y = pow(fmpz(3), (n-1)//512, fmpz(n))
            rejected = direct(y, fmpz(n), stats)
            stored = {0: 1}
            for k in range(S):
                stored[1 << k] = pow(3, (n-1)//(512 >> k), n)
            full = all_pairs(1 << S, stored, n, Counter())
            assert int(y) == stored[1] and prime == (pow(int(y), 256, n) == n-1)
            stats["compared"] += 1
            stats["prime"] += prime
            stats["full"] += full
            stats["direct"] += rejected
            stats["different"] += full != rejected
            if rejected != full:
                print("different decision", r, u, full, rejected)
            assert not (rejected and prime)
            if not full and not prime:
                survivors.append((r, u, n))
    print("replay", dict(stats), "unrejected composites", survivors)
    print("us per symbol at parity", stats["direct"]*6689.9224/stats["symbols"])


def price():
    rng = Random(338)
    for bits in (8192, 32768, 131072, 524288):
        samples = []
        start = process_time()
        for _ in range(7):
            n = rng.getrandbits(bits) | (1 << (bits-1)) | 1
            samples.append((fmpz(rng.randrange(1, n)), fmpz(n)))
        setup = process_time()-start
        elapsed = []
        for x, n in samples:
            start = process_time()
            value = x.jacobi(n)
            elapsed.append((process_time()-start)*1e6)
            assert value in (-1, 0, 1)
        elapsed.sort()
        print("bits, setup s, min/median/max us", bits, setup, elapsed[0], elapsed[3], elapsed[-1])


if __name__ == "__main__":
    rank_controls()
    individual()
    price()
