"""Read both rays of k*32768-1, then reproduce the prime pixels by XOR strips."""
from collections import Counter
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_midpoints import C, GRID, WIDTH, viewer_rows

H = WIDTH+1
BITS = 15
TOP = H*C-1


def diagonal():
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = html[html.index("function numberAt("):html.index("function changeInNumber(")]
    program = f"const W={WIDTH}, C={C}, both=true;\n" + mapping + """
    const line=primeProgression(C*(W+1)-1,C,W+1).reverse();
    for (let k=1;k<=C;k++){
        const n=k*(W+1)-1;
        if (numberAt(C+2-k,C-k)!==n || numberAt(C+k-2,C+k)!==n)
            throw Error("Mirrored diagonal mismatch");
    }
    process.stdout.write(line);
    """
    return np.frombuffer(viewer_rows(program), np.uint8)


def strips():
    """Apply each progression once, without using any prime labels or factorizations."""
    words = np.zeros(C+1, np.uint16)
    pairs = 0
    for d in range(3, isqrt(TOP)+1, 2):
        low = (d*d+1)//H+1
        first = low+(pow(H, -1, d)-low) % d
        if first > C:
            continue
        partner = (-pow(d, -1, H)) % H
        words[first::d] ^= d ^ partner
        pairs += 1+(C-first)//d
    return words[1:], pairs


def valuation(value):
    return (value & -value).bit_length()-1


def first_term(factors):
    total = 0
    for q, e in factors:
        height = valuation(q-1 if q % 4 == 1 else q+1)
        total += ((1 << valuation(e+1))-1) << (height-2)
    return total


def replay(words, viewer):
    histogram, group = Counter(), Counter()
    last = []
    for k, word in enumerate(words, start=1):
        n = H*k-1
        assert fmpz(n).is_prime() == viewer[k-1] == (word == 0)
        factors = [(int(q), e) for q, e in fmpz(n).factor()]
        divisors = [1]
        for q, e in factors:
            divisors = [d*q**i for d in divisors for i in range(e+1)]
        direct = 1 ^ n
        for d in divisors:
            direct ^= d
        assert direct % H == int(word)
        if viewer[k-1]:
            continue
        b = valuation(int(word))
        histogram[b] += 1
        if b > 1:
            p, = [q for q, e in factors if e % 2]
            assert b == valuation(p+1) and len(divisors) % 4 == 2
            if b >= 6:
                last.append((k, n, p, isqrt(n//p), b))
        # An independent literal folding calculation at the predicted boundary.
        j = first_term(factors)
        group[j] += 1
        for bits in (j.bit_length()+1, j.bit_length()+2):
            modulus = 1 << bits
            marked = set()
            for d in divisors:
                marked.symmetric_difference_update((min(d % modulus, -d % modulus),))
            assert bool(marked) == (j < modulus//4)
    assert histogram == {1: 14166, 3: 385, 4: 94, 5: 33, 6: 3, 7: 1, 8: 1}
    assert max(group) == 4096
    print("First mismatch bit, counts", sorted(histogram.items()))
    print("Last five (step, n, p, r, mismatch bit)", last)
    print("Largest folded initial degree and count", max(group), group[max(group)])


def short_proof():
    """A composite passing nine bits would have to be p*r^2 in these classes."""
    h = 512
    trials = []
    for r in range(3, isqrt(TOP//(h-1))+1, 2):
        if r*r % h != 1:
            continue
        p = -pow(r*r, -1, H) % H
        assert TOP//(r*r) < H
        trials.append((r, p, TOP//(r*r)))
        assert p*r*r > TOP or not fmpz(p).is_prime()
    print("r, least possible p, largest allowed p", trials)
    assert 16127*127**2 == H*7938-1 and fmpz(16127).is_prime()


def scaled_counterexample():
    """Same midpoint and prime endpoints, with the large exponents reduced."""
    from grid_record_extension import D, P, S, survivors

    a, p, s, r = 474_071_229, 257, 425, 257
    assert a in survivors() and all(fmpz(a+shift).is_prime() for shift in (-D, D))
    assert (P-p) % 24 == (S-s) % 24 == 0
    assert 32*a*a << p <= 1 << s <= 1 << (2*p)
    n = ((a*((1 << p)-1))**2 << s)-1
    q, rem = divmod(n, r*r)
    assert rem == 0 and fmpz(r).is_prime() and fmpz(q).is_prime()
    word = r ^ (r*r) ^ q ^ (q*r)
    assert valuation(word) == valuation(q+1) == 9
    print("Scaled midpoint, candidate bits, cofactor bits, first mismatch",
          a, n.bit_length(), q.bit_length(), valuation(word))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    assert H == 1 << BITS
    labels = diagonal()
    assert len(labels) == C and labels.sum() == 1700
    timings = []
    for _ in range(5):
        start = process_time()
        words, count = strips()
        timings.append(process_time()-start)
    print("Pixels, primes, proper pairs, median CPU seconds", len(labels),
          int(labels.sum()), count, round(median(timings), 6))
    assert np.array_equal((words % 512) == 0, labels)
    replay(words, labels)
    short_proof()
    scaled_counterexample()
