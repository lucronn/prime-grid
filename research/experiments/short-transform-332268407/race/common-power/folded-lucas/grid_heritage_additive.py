"""Check the shifted unitary-divisor count and poles after polynomial substitution."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_shift import D, FIRST, HIGH, STOP, W, screened


def first_active(w, degree, cutoff):
    stride = 2*degree
    j = (cutoff-1)//stride + 1
    while True:
        q = 1+j*stride
        if fmpz(q).is_prime() and pow(w, (q-1)//2, q) == pow(-1, j, q):
            assert pow(2, q-1, q*q) != 1
            return q
        j += 1


def degree_bound(log_x):
    """Sum distinct primitive pole counts without constructing a giant integer."""
    log_cutoff = arb(HIGH).log()
    eligible = active = used = 0
    scaled = arb(0)
    for q in range(HIGH+1, 2*HIGH, 2*D):
        if not fmpz(q).is_prime():
            continue
        eligible += 1
        if pow(W, (q-1)//2, q) != pow(-1, (q-1)//(2*D), q):
            continue
        active += 1
        if pow(2, q-1, q*q) == 1:
            continue
        log_q = arb(q).log()
        e = int((log_x/log_q).floor().unique_fmpz())
        margin = log_x-e*log_q
        if margin < log_cutoff:
            scaled += (q-1)*(-margin).exp()
            used += 1
    assert (eligible, active, used) == (36_605, 18_287, 18_039)
    bound = (log_x+scaled.log())/arb(2).log()
    assert 166_647_697 < bound < 166_647_698
    print("Eligible, active, distinct pole sets", eligible, active, used)
    print("log2 of combined degree lower bound", bound.str(24))


def target():
    live = screened()
    assert len(live) == STOP-FIRST and live.sum() == 6_292_830
    q = first_active(W, D, HIGH)
    assert q == 2_199_081_975_809
    print("First active q, Fermat quotient", q, (pow(2, q-1, q*q)-1)//q)
    last = STOP-1-int(np.argmax(live[::-1]))
    log_q = arb(q).log()
    log_x = (D//2)*arb(W*last*last).log()
    e = int((log_x/log_q).floor().unique_fmpz())
    threshold = ((e*log_q/(D//2)-arb(W).log())/2).exp()
    first = int(threshold.ceil().unique_fmpz())
    suffix = int(live[first-FIRST:].sum())
    bound = (e*log_q+arb(q-1).log())/arb(2).log()
    assert (last, e, first, suffix) == (50_363_415, 4_064_572, 50_362_791, 480)
    assert 166_647_649 < bound < 166_647_650
    print("Last t, e, threshold t, surviving suffix", last, e, first, suffix)
    print("log2 of the recurrence lower bound", bound.str(22))
    assert all(pow(W*(first+int(i))**2, D, q) != q-1
               for i in np.flatnonzero(live[first-FIRST:]))
    degree_bound(log_x)


def polynomial_remainder(a, b):
    """Use bit i for the coefficient of z^i in F_2[z]."""
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def polynomial_gcd(a, b):
    while b:
        a, b = b, polynomial_remainder(a, b)
    return a


def recurrence(bits):
    """Berlekamp–Massey for a binary sequence."""
    current = previous = 1
    history = length = 0
    gap = 1
    for i, bit in enumerate(bits):
        history = (history << 1) | bit
        if (current & history).bit_count() % 2:
            old = current
            current ^= previous << gap
            if 2*length <= i:
                previous, length, gap = old, i+1-length, 0
        gap += 1
    assert current.bit_length() == length+1
    return current


def label(t):
    return 1+16*t**4


def half(t, shift):
    n = label(t+shift)
    return sum(1 for d in range(1, 4*t*t+1) if n % d == 0 and gcd(d, n//d) == 1)


def projection_terms(maximum):
    """Expand the additive periods for the reduced grid B=4t², D=2."""
    terms = {}
    for d in range(1, maximum+1):
        factors = [int(p) for p, _ in fmpz(d).factor()]
        if any(p % 8 != 1 for p in factors):
            continue
        pieces = [(d, 1)]
        for p in factors:
            pieces += [(p*m, -sign) for m, sign in pieces]
        assert max(m for m, _ in pieces) == d*prod(factors)
        terms[d] = pieces
    return terms


def additive(terms, t, shift):
    n = label(t+shift)
    return sum(sign for d, pieces in terms.items() if d <= 4*t*t
               for m, sign in pieces if n % m == 0)


def cyclotomic(q, e):
    return sum(1 << (k*q**e) for k in range(q))


def private_period(q, e, t):
    """Actual coefficients for the divisor q^e over one full period."""
    divisor = q**e
    return sum(1 << s for s in range(q*divisor)
               if label(t+s) % divisor == 0 and label(t+s) % (q*divisor) != 0)


def reduced():
    q = first_active(4, 2, 2)
    assert q == 17
    # Complete recurrence when the only active primes in range are 17 and 41.
    terms = projection_terms(64)
    bound = sum(max(m for m, _ in pieces) for pieces in terms.values())
    assert set(terms) == {1, 17, 41}
    bits = []
    for s in range(2*bound+16):
        total = 0
        for t in (3, 4):
            count = additive(terms, t, s)
            assert count == half(t, s)
            total += count**23
        bits.append(total % 2)
    poly = recurrence(bits[:2*bound])
    assert poly == recurrence(bits)
    assert polynomial_remainder(poly, cyclotomic(q, 1)) == 0
    print("Full reduced recurrence degree, upper bound, forced degree",
          poly.bit_length()-1, bound, q*(q-1))
    # The largest power changes from 17 to 17² as t goes from 8 to 9.
    labels = list(range(5, 15))
    terms = projection_terms(4*labels[-1]**2)
    counts = [additive(terms, t, 0) for t in labels]
    assert counts == [half(t, 0) for t in labels]
    prime = [int(fmpz(label(t)).is_prime()) for t in labels]
    words = [private_period(q, 1 if t <= 8 else 2, t) for t in labels]
    totals = [0, 0, 0]
    for mask in range(1, 1 << len(labels)):
        chosen = [i for i in range(len(labels)) if mask >> i & 1]
        e = 1 if labels[chosen[-1]] <= 8 else 2
        assert sum(counts[i]**23 for i in chosen) % (1 << 23) == sum(prime[i] for i in chosen)
        word = 0
        for i in chosen:
            if 4*labels[i]**2 >= q**e:
                word ^= words[i]
        assert polynomial_gcd(word, cyclotomic(q, e)) == 1
        totals[e] += 1
    print("Small primes, verified subsets at e=1 and e=2",
          [labels[i] for i, flag in enumerate(prime) if flag], *totals[1:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    target()
    reduced()
    print("CPU seconds", process_time()-start)
