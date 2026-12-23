"""Extract prime positions from one binary Euler product and project a fresh band."""

from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_cm import STOP as START, cm_mask
from proth_eta import COUNT, EXPONENT
from proth_eta_artin import clear, selected
from proth_eta_inverse import small_primes
from principal_xor import direct


STOP = START + (1 << 20)
ELIGIBLE = 4_798_574
MASK_SHA = "1d47aeb9eaab40783b050cb537734637c79cfe913080a7a26016fc07bf25e51e"
HITS = [
    (63_810_049, 17_183_138_867),
    (239_469, 17_183_266_159),
    (36_290_396, 17_183_297_267),
    (55_994_971, 17_183_306_891),
    (2_240_531, 17_183_347_231),
    (64_606_323, 17_183_447_819),
    (22_400_905, 17_183_578_499),
    (54_010_988, 17_183_618_197),
    (56_079_033, 17_183_650_961),
    (33_586_703, 17_183_802_121),
    (38_786_243, 17_183_942_011),
]


def euler_digits(bound):
    """Greedily divide F by 1+X^j at each lowest nonconstant monomial."""
    limit = (1 << (bound+1)) - 1
    f = 1
    step = 1
    while 5*step <= bound:
        for j in range(5*step, bound+1, 6*step):
            f |= 1 << j
        step *= 2
    while f != 1:
        tail = f ^ 1
        j = (tail & -tail).bit_length()-1
        if j % 2:
            yield j
        # In characteristic two the product over all doublings gives the inverse.
        while j <= bound:
            f ^= (f << j) & limit
            j *= 2


def powers(bound):
    for p in small_primes(bound):
        if p % 6 == 5:
            d = p
            while d <= bound:
                yield d
                d *= p


def projected(m, length, cutoff):
    """Return the section of the log derivative after removing small Euler factors."""
    values = bytearray([1])*length
    for d in powers(cutoff):
        start = (-pow(2, -m, d)-2)*pow(3, -1, d) % d
        for t in range(start, length, d):
            values[t] ^= 1
    return values


def candidates(m, count):
    cutoff = 3*count
    small = list(small_primes(cutoff))
    return {t: 1+((2+3*t) << m) for t in range(count)
            if all((1+((2+3*t) << m)) % p for p in small)}


def test_small():
    for m, length in ((7, 8), (9, 8), (11, 8), (13, 16), (15, 32), (17, 64)):
        labels = candidates(m, length)
        start = process_time()
        bits = projected(m, length, (1 << m)-1)
        found = {t for t in labels if bits[t]}
        elapsed = process_time()-start
        start = process_time()
        for _ in range(100):
            primes = {t for t, n in labels.items() if pow(3, (n-1)//2, n) == n-1}
        baseline = (process_time()-start)/100
        assert found == primes == {t for t, n in labels.items() if fmpz(n).is_prime()}
        if m <= 11:
            limit = 1+((3*length-1) << m)
            start = process_time()
            odd = set(euler_digits(limit))
            greedy = process_time()-start
            primary = set(powers(limit))
            assert odd == primary | {3*d for d in primary if 3*d <= limit}
            assert found == {t for t, n in labels.items() if n in odd}
            expected = actual = 0
            for t, n in labels.items():
                actual ^= direct(n, m+8) >> m
                if t in found:
                    expected ^= 2+3*t
            assert actual == expected
            print("greedy bound, odd digits, CPU ms, XOR", limit, len(odd),
                  round(1000*greedy, 4), actual)
        print("small m, eligible, primes, projected/proof CPU ms", m, len(labels),
              len(found), round(1000*elapsed, 4), round(1000*baseline, 5))


def pole_check():
    ctx.prec = 120
    total = arb(0)
    exponent = 9_491_223
    for p in (34_359_742_883, 34_359_742_919):
        assert p % 6 == 5 and fmpz(p).is_prime()
        log_ratio = exponent * arb(p).log()/arb.const_log2() - EXPONENT
        assert -1 < log_ratio < 0
        ratio = (arb.const_log2()*log_ratio).exp()
        degree = ratio*(p-1)/p
        total += degree
        h = -pow(2, -EXPONENT, p) % p
        print("base, log2(d/W), phi(d)/W, multiplier", p,
              log_ratio.str(14), degree.str(14), h)
        assert h >= 3*COUNT or h % 3 != 2
    assert total > arb("1.74")


def interval():
    flags = bytearray([1])*(STOP-START)
    for p in small_primes(isqrt(STOP)):
        first = (-START-1) % p
        flags[first::p] = bytes((len(flags)-first+p-1)//p)
    return [START+i+1 for i, prime in enumerate(flags) if prime]


def locations(primes, width):
    """One residue shared by all primes of a block; m is odd."""
    out = []
    for i in range(0, len(primes), width):
        group = primes[i:i+width]
        modulus = prod(group, start=fmpz(1))
        root = pow((modulus-1)//2, EXPONENT, modulus)
        for p in group:
            k = int(root % p)
            if k < 3*COUNT and k % 3 == 2:
                out.append((k//3, p))
    return out


def scalar(primes):
    out = []
    for p in primes:
        k = int(pow(fmpz((p-1)//2), EXPONENT, p))
        if k < 3*COUNT and k % 3 == 2:
            out.append((k//3, p))
    return out


def crosscheck(primes):
    # A separate enumeration and Fermat inversion, including primes with no hit.
    out = []
    j = 0
    for p in range(START+2, STOP+1, 2):
        if p % 3 == 0 or not fmpz(p).is_prime():
            continue
        assert p == primes[j]
        j += 1
        k = p - pow(2, p-1-EXPONENT, p)
        if k < 3*COUNT and k % 3 == 2:
            out.append((k//3, p))
    assert j == len(primes)
    return out


def masked(before, rows):
    hits = [(t, p) for t, p in rows if selected(before, t)]
    for t, p in hits:
        n = (1+(2+3*t)*pow(2, EXPONENT, p*p)) % (p*p)
        assert n and n % p == 0 and fmpz(p).is_prime()
    return hits


def euler_mask():
    before = cm_mask()
    assert masked(before, HITS) == HITS
    after = clear(before, HITS)
    assert sha256(after).hexdigest() == MASK_SHA
    return after


def replay():
    before = cm_mask()
    primes = interval()
    euler = [p for p in primes if p % 3 == 2]
    print("all primes, Euler primes", len(primes), len(euler))
    for width in (0, 2, 4, 16, 64, 256):
        times = []
        for _ in range(3):
            start = process_time()
            got = locations(euler, width) if width else scalar(euler)
            times.append(process_time()-start)
        if width == 0:
            reference = got
        assert got == reference
        print("projection width, median CPU ms", width or 1, round(1000*median(times), 4))
    controls = scalar([p for p in primes if p % 3 == 1])
    all_hits = sorted(reference+controls, key=lambda row: row[1])
    assert crosscheck(primes) == all_hits
    assert all(2*isqrt((2+3*t)//2)**2 != 2+3*t for t, _ in all_hits)
    hits = masked(before, all_hits)
    assert hits == HITS
    print("raw and eligible by class", Counter(p % 3 for t, p in all_hits),
          Counter(p % 3 for t, p in hits))
    print("verified", hits)
    after = clear(before, hits)
    assert int.from_bytes(after, "little").bit_count() == ELIGIBLE
    assert sha256(after).hexdigest() == MASK_SHA
    print("limit, left, hash", STOP, ELIGIBLE, MASK_SHA)


if __name__ == "__main__":
    test_small()
    pole_check()
    replay()
