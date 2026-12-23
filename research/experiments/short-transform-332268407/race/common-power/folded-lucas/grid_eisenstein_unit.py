"""One common exponent and one quadratic for the unit-numerator grid."""
from hashlib import sha256
from math import ceil, comb, exp, gcd, lcm, log, log1p, prod
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from statistics import median
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd as mp_gcd, mpz, powmod

from grid_eisenstein_address import inverse_odd, representatives, unpack
from grid_eisenstein_monomial import YEAR
from grid_eisenstein_wheel import balanced, product, segments

CUTOFF = 33_000_000
D_LIMIT = 9_000_000
LIMIT = 1 << 28
MOD = 1 << 26
SLOTS = MOD//8


def seconds():
    r = getrusage(RUSAGE_CHILDREN)
    return process_time()+r.ru_utime+r.ru_stime


def positions():
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"unit"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source),
             "-o", exe], check=True)
        data = run([exe], stdout=PIPE, check=True).stdout
    coords = np.frombuffer(data, dtype="<u4")
    assert sha256(data).hexdigest() == "4682cfd2cf23811f3bba15f3033ffa757655020c081de1bcd872f5d6675483f3"
    assert (coords[1:] > coords[:-1]).all() and (coords & 1).all()
    assert coords[0] == 1 and coords[-1] < LIMIT
    print("All b count, sum, digest", len(coords), int(coords.sum()), sha256(data).hexdigest())
    return coords


def build():
    blocks = []
    powers = []
    log_rate = -log(2)
    for primes in segments(CUTOFF):
        log_rate += float(np.log1p(-1/primes).sum())
        blocks.append(product(primes[primes > 3].tolist()))
        for p in primes[(primes <= D_LIMIT) & (primes % 3 == 1)].tolist():
            value = p
            while value <= D_LIMIT//p:
                value *= p
            powers.append(value)
    d_lcm = product(powers)
    k = balanced(blocks)*d_lcm
    ln2, ln3 = arb(2).log(), arb(3).log()
    goal = 50_000_000*arb(10).log()+28*ln2
    m = int(((goal-arb(int(k)).log())/ln3).ceil().unique_fmpz())
    w = next(i for i in range(1, 24) if gcd(i, 6) == 1 and
             (int(k % 8)*i*pow(3, m, 8)) % 8 == 3)
    k *= w
    log_k = arb(int(k)).log()
    log_z = log_k+m*ln3
    assert log_z > goal and m*ln3 > 2*log_k+arb(4).log()
    print("D lcm, K bits, m, w", d_lcm.bit_length(), k.bit_length(), m, w)
    low = (2*log_z-56*ln2)/arb(10).log()
    high = (2*log_z+ln2)/arb(10).log()
    assert 100_000_001 < low < high < 100_000_019
    print("log10 N lower, upper", low, high)
    print("Proof slack above 4K^2 in bits", (m*ln3-2*log_k)/ln2-2)
    # Z > 256, so log2(1 + 1/Z) < 0.01.
    exponent = (2*log_z-arb(6).log())/ln2
    assert 332_192_868 < exponent < arb("332192868.99")
    print("log2(Z^2/6)", exponent)
    z = int(k % MOD)*pow(3, m, MOD) % MOD
    t = z*(z+1) % MOD
    assert (m, w, z, t) == (70_666_108, 7, 32_445_451, 34_262_148)
    print("Z,T mod 2^26, generic survival", z, t, exp(log_rate))
    digest = sha256(k.to_bytes((k.bit_length()+7)//8, "little")).hexdigest()
    assert digest == "61057aa10f729413efe4a4547815c7091501dd06a8ccd7b4be572fb490f287b5"
    print("K digest", digest)
    return t, exp(log_rate)


def classes(coords):
    for end, count, total, distinct, minima in (
        (1 << 27, 11_806_538, 697_472_196_784_460, 6_628_979, 274_917_436_337_323),
        (LIMIT, 20_274_137, 2_387_422_303_533_341, 7_799_202, 494_601_600_479_800),
    ):
        keep = coords[coords < end]
        res = keep % (1 << 25)
        slot = np.minimum(res, (1 << 25)-res) >> 1
        minimum = np.full(SLOTS, LIMIT, dtype=np.uint32)
        np.minimum.at(minimum, slot, keep)
        unique = minimum[minimum != LIMIT]
        assert (len(keep), int(keep.sum())) == (count, total)
        assert (len(unique), int(unique.sum())) == (distinct, minima)
        print("Cutoff, total, sum, distinct, sum", end, len(keep), int(keep.sum()),
              len(unique), int(unique.sum()))
    return unique


def tags_for(unique, t):
    chosen = np.zeros(SLOTS, dtype=np.uint32)
    for start in range(0, len(unique), 1 << 18):
        b = unique[start:start+(1 << 18)].astype(np.uint64)
        d = (3*b*b+1)//4
        tags = (1+np.uint32(t)*inverse_odd(d.astype(np.uint32))) % MOD
        assert (tags % 8 == 5).all()
        assert (((tags.astype(np.uint64)-1)*(d % MOD)) % MOD == t).all()
        chosen[tags >> 3] = b
    assert np.count_nonzero(chosen) == len(unique)
    assert (chosen[0], chosen[SLOTS//2]) == (32_078_655, 18_252_993)
    chosen[0] = chosen[SLOTS//2] = 0
    digest = sha256(chosen.astype("<u4", copy=False)).hexdigest()
    assert digest == "382af04bec7d2c655ab2f51720108786f4abb2194030caa16bb71a944a5908e5"
    assert np.count_nonzero(chosen) == 7_799_200
    print("Kept tags, digest", np.count_nonzero(chosen), digest)
    return chosen


def check_pairs(live):
    size = int(live.sum())
    patterns = 1+size+comb(size, 2)
    assert 2**44 < patterns < 2**45
    print("Hit sets", patterns)
    half = MOD//2
    for first in (0, 30030, 1_414_213, SLOTS-1):
        table = representatives(live, first, shift=3)
        single = 8*first+5
        assert table[(single % half) >> 3] != single
        # Count and check every feasible pair at this first reading.
        pairs = 0
        for start in range(0, SLOTS, 1 << 18):
            x = 8*np.arange(start, start+(1 << 18), dtype=np.uint32)+5
            y = (8*first+1)*inverse_odd(x) % MOD
            valid = (x < y) & live[x >> 3] & live[y >> 3]
            a, b = x[valid], y[valid]
            first_chosen = table[(a % half) >> 3] == a
            assert (first_chosen ^ (table[(b % half) >> 3] == b)).all()
            assert (a*b % MOD == 8*first+1).all()
            pairs += len(a)
            if len(a):
                rep = int(a[0] if first_chosen[0] else b[0])
                second = (rep % half) >> 3
                assert unpack(first, second, table, shift=3) == [a[0], b[0]]
        assert pairs == np.count_nonzero(table)
        print("First reading, pairs", first, pairs)


def budget(size, survival):
    p = 1/(100_000_019*log(10)*survival)
    odds = p/(1-p)

    def one_or_two(n):
        return exp(n*log1p(-p))*(n*odds+comb(n, 2)*odds**2)

    # This population lies on the increasing branch.
    assert size*(size-1)*odds**2 < 2 and one_or_two(size) > .5
    left, right = 0, size
    while right-left > 1:
        mid = (left+right)//2
        if one_or_two(mid) < .5:
            left = mid
        else:
            right = mid
    assert one_or_two(left) < .5 <= one_or_two(right)
    any_hit = ceil(-log(2)/log1p(-p))
    assert (any_hit, right) == (5_176_145, 5_895_586)
    print("Modeled p, one or two at full size", p, one_or_two(size))
    for n in (any_hit, right):
        bits = n*332_192_806-9*28*LIMIT
        print("Tests, s/test, dense TB, write years", n, YEAR/n,
              bits/8e12, bits*332_192_868/(8*320e9*YEAR))


def reduced(bs, m):
    ds = [(1+3*b*b)//4 for b in bs]
    base = lcm(*ds)
    u = 3**m
    w = next(i for i in range(1, 24) if gcd(i, 6) == 1 and i*base*u % 8 == 3)
    k = base*w
    assert u > 4*k*k
    z = u*k
    t = z*(z+1)
    return z, t, [1+t//d for d in ds]


def controls():
    counts = [0, 0, 0]
    for length, m in ((8, 49), (8, 50), (8, 80), (12, 112)):
        bs = list(range(1, 2*length, 2))
        z, t, labels = reduced(bs, m)
        flags = [bool(fmpz(n).is_prime()) for n in labels]
        common = pow(2, t//6, prod(labels))
        for b, n, prime in zip(bs, labels, flags):
            assert n % 8 == 5
            signed = b if b % 4 == 3 else -b
            linear = signed*(2*(common % n)-1)+2*z+1
            assert (gcd(b, n) == 1 and linear % n == 0) == prime
        # Keep the two low-bit reservations clear on this smaller grid.
        slots = 16
        while slots <= SLOTS:
            tags = [n % (8*slots) for n in labels]
            if len(set(tags)) == length and all(x % (4*slots) != 5 for x in tags):
                break
            slots *= 2
        assert slots <= SLOTS
        for mask in range(1 << length):
            case = [i for i in range(length) if mask & (1 << i)]
            hits = [i for i in case if flags[i]]
            modulus = prod(labels[i] for i in case)
            x = common % modulus
            y = x*x-x+1
            g = gcd(modulus, y)
            assert g == prod(labels[i] for i in hits)
            first = (g % (8*slots)) >> 3
            live = np.zeros(slots, dtype=bool)
            live[[tags[i] >> 3 for i in case]] = True
            table = representatives(live, first, shift=3)
            selected = [i for i in case if table[(tags[i] % (4*slots)) >> 3] == tags[i]]
            second_gcd = gcd(prod(labels[i] for i in selected), y)
            second = (second_gcd % (4*slots)) >> 3
            assert unpack(first, second, table, shift=3) == sorted(tags[i] for i in hits)
            counts[len(hits)] += 1
    assert counts == [1472, 2304, 1088]
    print("Reduced subsets by hit count", counts)


def linear_counterexample():
    # With a nonunit b, a bare linear gcd can retain a proper divisor.
    b = 67
    z = 3**87 * 5 * 2_452_755_550_274_034_005
    t = z*(z+1)
    n = 1+t//((3*b*b+1)//4)
    x = pow(2, t//6, n)
    assert z % 8 == 3 and n % (67*67) == 0
    assert gcd(b*(2*x-1)+2*z+1, n) == 67
    assert gcd(x*x-x+1, n) == 1


def shared(labels, t):
    modulus = prod(labels)
    x = powmod(2, t//6, modulus)
    return mp_gcd(modulus, x*x-x+1)


def separate(labels, _t):
    result = mpz(1)
    for n in labels:
        x = powmod(2, (n-1)//6, n)
        if (x*x-x+1) % n == 0:
            result *= n
    return result


def benchmark():
    # Include the one certified prime and successively more composites.
    base = 1_945_891_736_408_598_769_277_851
    bs = [b for b in range(1, 1754, 2) if base % ((1+3*b*b)//4) == 0]
    z, t, ns = reduced(bs, 109)
    assert len(bs) == 40 and z == 11*base*3**109
    primes = [b for b, n in zip(bs, ns) if fmpz(n).is_prime()]
    assert primes == [511]
    labels = [mpz(ns[bs.index(511)])]
    labels.extend(mpz(n) for b, n in zip(bs, ns) if b != 511)
    t = mpz(t)
    for count, repeats in ((4, 31), (12, 15), (20, 11), (40, 9)):
        sample = labels[:count]
        times = {shared: [], separate: []}
        for i in range(repeats):
            for method in ((shared, separate) if i % 2 else (separate, shared)):
                start = process_time_ns()
                answer = method(sample, t)
                times[method].append((process_time_ns()-start)/1e6)
                assert answer == labels[0]
        joint, single = median(times[shared]), median(times[separate])
        print("Batch, shared ms, individual ms, ratio", count, joint, single, joint/single)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = seconds()
    with ctx.workprec(160):
        t, survival = build()
    chosen = tags_for(classes(positions()), t)
    live = chosen != 0
    check_pairs(live)
    budget(int(live.sum()), survival)
    controls()
    linear_counterexample()
    benchmark()
    print("CPU seconds", seconds()-start)


if __name__ == "__main__":
    main()
