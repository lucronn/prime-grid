"""A binary cyclic recurrence for a square-sign screen and an exact decision bit."""

from collections import Counter
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent


def rotate(value, shift, n, mask):
    shift %= n
    return ((value << shift) & mask) | (value >> (n-shift))


def cyclic(n):
    """Three length-n polynomials, packed over F2. No trial division in this flow."""
    if n < 7 or n % 8 != 7 or n % 3 == 0:
        raise ValueError("use n = 7 mod 8 coprime to three")
    mask = (1 << n)-1
    half = n//2
    a, b, c = 1, 0, 1
    for i in range(1, half+1):
        if i == half:
            prime_power = a >> (n-1)
        shift = -8*(2*i-1)
        a ^= rotate(a, shift, n, mask)
        b ^= c ^ rotate(b, shift, n, mask)
        if i < half:
            c ^= a ^ rotate(c, -16*i, n, mask)
    return prime_power, rotate(a, 1, n, mask), rotate(b, 1, n, mask)


def direct_decision(n):
    """The shorter recurrence in the rescaled variable X^16."""
    mask = (1 << n)-1
    value = 1
    for i in range(2, n//2+1):
        value ^= rotate(value, i, n, mask)
    return (value >> (-pow(16, -1, n) % n)) & 1


def distinct_primes(n):
    factors = []
    q = 3
    while q*q <= n:
        if n % q == 0:
            factors.append(q)
            while n % q == 0:
                n //= q
        q += 2
    if n > 1:
        factors.append(n)
    return factors


def reference(n, primes):
    """Primitive projector by inclusion-exclusion and a direct square convolution."""
    mask = (1 << n)-1
    projection = 0
    radical = 1
    for q in primes:
        radical *= q
    for i in range(radical):
        if gcd(i, radical) == 1:
            projection |= 1 << (i * (n//radical))
    ans = 0
    for x in range(1, n, 4):
        ans ^= rotate(projection, x*x, n, mask)
    return projection, ans


def full_recurrence(n):
    """Separate z^4=1 calculation retaining every coefficient of z."""
    mask = (1 << n)-1
    prev = [1, 0, 0, 0]
    cur = [1, 1, 0, 0]
    for i in range(1, n-1):
        nxt = [cur[j] ^ cur[j-1] ^ prev[j-1] ^ rotate(prev[j-1], -8*i, n, mask)
               for j in range(4)]
        prev, cur = cur, nxt
    assert cur[1] == 0 and cur[0] == cur[2]
    return rotate(cur[3], 1, n, mask), rotate(cur[0], 1, n, mask)


def discrepancy(n, output):
    """Compute all signs using t² alone. Each bit is one for a disagreement."""
    return [((output >> (t*t % n)) & 1) ^ int(t % 4 in (1, 2)) for t in range(n)]


def grid(n, primes, word):
    """Compare actual mismatches with those forced by one mixed-sign root."""
    b = n
    while b % primes[0] == 0:
        b //= primes[0]
    a = n//b
    a, b = min(a, b), max(a, b)
    h = (1-2*b*pow(b, -1, a)) % n
    assert h*h % n == 1 and h not in (1, n-1)
    count = sum(word[t] ^ word[t*h % n] for t in range(n))
    expected = 4*sum((2*b*i+a)//(2*a) for i in range(1, a//2+1))
    assert count == expected and count <= 2*sum(word)
    assert abs(2*a*count - b*(a*a-1)) <= a*a-1
    return count


def unit_exponents(n):
    """Check the restricted span using binary elimination on cyclic shifts."""
    primes = distinct_primes(n)
    projection, _ = reference(n, primes)
    mask = (1 << n)-1
    basis = {}
    count = 0
    aggregate = 0
    for i in range(1, n):
        if gcd(n, i) > 1:
            continue
        count += 1
        row = rotate(projection, i, n, mask)
        aggregate ^= row
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    squarefree = all(n % (q*q) != 0 for q in primes)
    if squarefree:
        assert len(basis) == count and aggregate == projection
    else:
        target = projection
        for pivot in sorted(basis, reverse=True):
            if (target >> pivot) & 1:
                target ^= basis[pivot]
        assert target
    return count, squarefree


def minimum_orientation(n):
    """Enumerate inverse pairs of coefficients on tiny rings."""
    projection, _ = reference(n, distinct_primes(n))
    smallest = min(distinct_primes(n))
    required = (smallest-1)//2
    shifts = [rotate(projection, i, n, (1 << n)-1) ^
              rotate(projection, -i, n, (1 << n)-1) for i in range(1, n//2+1)]
    attempts = 0
    for length in range(1, required+1):
        for selected in combinations(shifts, length):
            total = 0
            for s in selected:
                total ^= s
            attempts += 1
            if total == projection:
                assert length == required
                return attempts
    raise AssertionError("shortest orientation missing")


def check():
    stats = Counter()
    examples = []
    for n in range(7, 2048, 8):
        if n % 3 == 0:
            continue
        decision, projection, signal = cyclic(n)
        assert decision == direct_decision(n)
        word = discrepancy(n, signal)
        # The independent comparison obtains the factorization after the trial.
        primes = distinct_primes(n)
        assert decision == int(len(primes) == 1)
        assert (projection, signal) == reference(n, primes)
        if n <= 511:
            assert full_recurrence(n) == (projection, signal)
            stats["four_register_checks"] += 1
        if primes == [n]:
            assert not any(word)
            stats["primes"] += 1
        elif len(primes) > 1:
            stats["mixed_inputs"] += 1
            stats["mixed_starts"] += n
            stats["rejected_starts"] += sum(word)
            stats["forced_mismatches"] += grid(n, primes, word)
        else:
            stats["proper_prime_powers"] += 1
        if n in (7, 23, 55, 319, 343, 1855, 2047):
            examples.append(dict(n=n, decision=decision, rejected_starts=sum(word),
                                 signal_weight=signal.bit_count()))
        stats["all_starts"] += n
        stats["moduli"] += 1
    for n in range(9, 36, 2):
        stats["orientation_masks"] += minimum_orientation(n)
    for n in range(3, 512, 2):
        count, squarefree = unit_exponents(n)
        stats["unit_columns"] += count
        stats["squarefree_bases" if squarefree else "excluded_spans"] += 1
    for n in range(15, 512, 24):
        assert full_recurrence(n) != reference(n, distinct_primes(n))
        stats["excluded_multiples_of_three"] += 1
    return dict(stats=dict(stats), examples=examples)


def block_replay():
    cases = []
    for m, length in ((6, 8), (8, 16), (10, 8)):
        numbers = [((5+6*j) << m)-1 for j in range(length)]
        assert max(numbers) < ((1 << m)-1)**2
        outputs = [direct_decision(n) for n in numbers]
        reference_bits = [int(all(n % d for d in range(2, isqrt(n)+1))) for n in numbers]
        assert outputs == reference_bits
        cases.append(dict(m=m, inputs=length, bits="".join(map(str, outputs))))
    return cases


def scale():
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    m = sieve["m"]
    width = m+31
    assert width == 332192839
    assert sieve["trial_limit"] == 1 << 27
    # Grid error after choosing a smaller and a larger coprime factor.
    assert (width-1)//2 > 160
    assert 2**54 * (2**160 + (2**27+1)**2) < (2**27+1)**2 * 2**160
    prob_num, prob_den = 3*(1 << 54)+1, 1 << 56
    assert (prob_num**309 << 128) < prob_den**309
    assert (prob_num**309 * 5_000_000 << 105) < prob_den**309
    assert (prob_num**308 << 128) >= prob_den**308
    assert 10*(width//27) < (1 << 27)
    return dict(width=width, response_upper="3/4+2^-56", independent_starts=309,
                one_false_pass_exponent=-128, five_million_false_pass_exponent=-105,
                shift_count_log2_lower=m+29, dense_bytes_log2_lower=m+27,
                prime_sparse_terms_log2_lower=m+29, unit_only_terms_log2_lower=m+28)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial run")
    start = perf_counter()
    trials = block_replay()
    trial_seconds = perf_counter()-start
    result = dict(**check(), blocks=trials, benchmark=scale())
    seconds = perf_counter()-start
    path = HERE/"cyclic_sign.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, trial_seconds=trial_seconds,
                           total_seconds=seconds), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result["stats"], trials, result["benchmark"])
    print("blocks and total seconds", round(trial_seconds, 4), round(seconds, 4))


if __name__ == "__main__":
    main()
