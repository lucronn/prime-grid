"""One binary reply, including wrap-aware residue cuts and exact rate bounds."""

from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def first_primes():
    found = []
    for n in range(2**25 + 1, 2**25 + 1000, 2):
        if prime(n):
            found.append(n)
            if len(found) == 2:
                return tuple(found)
    raise AssertionError("short prime search exhausted")


def residue_masks():
    masks = branches = cutoffs = wrong_wrap = dropped = 0
    for size, q in product((16, 32), (1, 3, 4, 5, 8, 11)):
        bins = size//4
        for shift in range(size):
            # Two affine endpoints per residue. The complementary answer
            # can occupy two runs in one residue.
            def answer(z, r):
                low = (3*r + shift) % (size//2)
                high = size//2 + (5*r + shift + 1) % (size//2)
                return int(low <= z < high)

            oracle = [answer(z, z % q) for z in range(size)]
            observations = [[], []]
            mass = sum(answer(z, r) for z in range(size) for r in range(q))
            for offset, constant in zip((0, shift, (2*shift+1) % size), (31, 37, 41)):
                hits = [prime(constant + 30*x) for x in range(size)]
                count = [0]*(q*bins)
                products = [[0]*(q*bins) for _ in range(2)]
                for x in range(size):
                    z = (x-offset) % size
                    count[(x % q)*bins+x//4] += hits[x]
                    for r in range(q):
                        carried = (r-offset+size*(x < offset)) % q
                        bit = answer(z, carried)
                        products[bit][r*bins+x//4] += 1
                        if r == x % q:
                            assert bit == oracle[z]
                            wrong_wrap += answer(z, (r-offset) % q) != bit
                assert sum(products[1]) == mass
                squared = sum(max(0, 2*q*bins*n-size)**2 for n in count)
                for bit, row in enumerate(products):
                    covered = sum(n > 0 for n in row)
                    assert 4*covered - sum(row) <= 4*2*4*q
                    exact = sum(hits[(z+offset) % size] for z in range(size)
                                if oracle[z] == bit)
                    assert exact <= sum(n for n, inside in zip(count, row) if inside)
                    strict = sum(n for n, inside in zip(count, row) if inside == 4)
                    dropped += strict < exact
                    observations[bit].append((exact, covered, squared))
                    branches += 1
            for rows in observations:
                rows.sort(key=lambda row: -row[0])
                for k in (1, 2, 3):
                    chosen = rows[:k]
                    excess = sum(2*q*bins*n-size*covered for n, covered, _ in chosen)
                    assert max(0, excess)**2 <= k*q*bins*sum(row[2] for row in rows)
                    cutoffs += 1
            masks += 1
    assert wrong_wrap and dropped
    print("masks", masks, "slot branches", branches, "cutoffs", cutoffs,
          "wrong wrap", wrong_wrap, "missing boundaries", dropped)


def selection():
    # D=128, N<2^17, so a composite passing Euler has x*y<8.
    labels = [1+128*(6*i+5) for i in range(128)]
    truth = [prime(n) for n in labels]
    primary = [((n-1)//128) % 128 > 8 and pow(3, (n-1)//2, n) == n-1
               for n in labels]
    rejection = [n % 5 == 0 or n % 7 == 0 for n in labels]
    assert all(not passed or hit for passed, hit in zip(primary, truth))
    assert all(not rejected or not hit for rejected, hit in zip(rejection, truth))
    size = len(labels)
    for answer in (rejection, [not passed for passed in primary]):
        actual = sum(truth[j if answer[i] else i] for i, j in product(range(size), repeat=2))
        kept = sum(hit and not switch for hit, switch in zip(truth, answer))
        assert actual == size*kept + sum(answer)*sum(truth)
    print("toy pairs per policy", size**2, "primes", sum(truth),
          "proof hits", sum(primary), "sieve rejects", sum(rejection))


def upper_root(value):
    scale = 10**45
    return F(isqrt(value.numerator*scale**2 // value.denominator)+1, scale)


def physical():
    m = 56*2**17
    wheel_low = F(3240017066179, 10**14)
    wheel_high = F(3240017180909, 10**14)
    log_low = 332192808*F(693147180559945, 10**15)
    log_high = 332192809*F(693147180559946, 10**15)
    baseline = (1-F(1, 2**100))/(wheel_high*log_high)
    main = (1+F(1, 2**40))*F(332192809, 332192808)/(1-F(1, 2**100))

    def deviation(budget, bins, moduli_sum):
        variance = F(budget+2, 2**(61979658-budget))
        return bins*upper_root(variance*m*moduli_sum)/baseline

    original = 61979500
    arbitrary = 2*(main + deviation(original, 1, 1))
    periodic = main + 2*deviation(original, 1, 2**48)
    bins = 2**60
    largest = 2**64
    all_moduli = largest*(largest+1)//2
    masks = (main*(1+F(1, 2**25))**2*(1+F(8*2**20, bins))
             + 2*deviation(61979200, bins, all_moduli))
    assert arbitrary < 2+F(7, 10**9)
    assert periodic < F(1009, 1000)
    assert masks < 1+F(63, 10**9)
    for name, ratio in (("any bit", arbitrary), ("periodic", periodic), ("masks", masks)):
        print(name, "upper x1e15", ceil(ratio*10**15))

    # Include the interval endpoint one step after the last slot.
    assert 110730963 + 221229713 + 2*116055 == 332192808-22
    assert F(144, 2**22) + F(216, 2**18) < F(1, 2**10)
    tight_main = ((1+F(1, 2**40))*(1+F(1, 2**10)/log_low)
                  / (1-F(1, 2**100)))
    bins = 2**70
    tight = (tight_main*(1+F(1, 2**25))**2*(1+F(8*2**20, bins))
             + 2*deviation(61979200, bins, all_moduli))
    assert tight < 1+F(5961, 10**11)
    print("narrow band upper x1e15", ceil(tight*10**15))

    first, second = first_primes()
    assert first*second < 2**64 and second < 2**26
    reject = F(first+second-1, first*second)
    lower = reject-F(1, 2**100)
    assert lower > F(5, 10**8)
    maximum = (1+F(1, 2**40))/(wheel_low*log_low) + F(1, 2**100)
    assert F(1, 2**23) < baseline < maximum < F(14, 10**8)
    guard_loss = F(1, 2**86)
    proof_rate = 2-maximum-guard_loss/baseline
    assert proof_rate > F(19999998, 10**7)
    print("primes", first, second, "modulus", first*second,
          "sieve lift lower x1e15", (1+lower)*10**15//1,
          "proof lift lower x1e15", proof_rate*10**15//1)
    words = (332192809+31)//32
    print("32-bit input words", words, "updates", 2*words, "bytes", 4*words)
    # For repeated independent draws, log(2)*(1-p)/p <= n50 <= ceil(log(2)/p).
    for name, lo, hi in (("sieve", baseline*(1+lower)-2*guard_loss,
                          maximum*(1+reject+F(1, 2**100))),
                         ("proof", baseline*proof_rate-guard_loss, 2*maximum)):
        left = ceil(F(693147180559945, 10**15)*(1-hi)/hi)
        right = ceil(F(693147180559946, 10**15)/lo)
        print(name, "half chance draws", left, right)


if __name__ == "__main__":
    residue_masks()
    selection()
    physical()
