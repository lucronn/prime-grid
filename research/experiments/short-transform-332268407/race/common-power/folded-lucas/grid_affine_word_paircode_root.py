"""Compare full powers with the product of local characters on small labels."""
from collections import Counter
from itertools import chain
from math import prod

from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_affine_word_paircode import BITS, D, K, P, SEED, make_pairs, multiplier


def production():
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    entries = list(chain.from_iterable(pairs))
    factorizations = []
    for value in entries:
        factors = {int(p): e for p, e in fmpz(value).factor()}
        assert prod(p**e for p, e in factors.items()) == value
        assert all(p > 3 and fmpz(p).is_prime() for p in factors)
        factorizations.append(factors)
    counts = Counter(p for factors in factorizations for p in factors)
    for factors in factorizations:
        assert any(e == 1 and counts[p] == 1 for p, e in factors.items())
    print("Entries with an exclusive simple prime", len(entries))
    assert 2*D == 1 << 18 and K >= 20
    ctx.prec = 128
    for index in (0, (1 << BITS)-1):
        base = multiplier(pairs, index) << K
        log_base = arb(base).log()/arb(2).log()
        assert log_base < 4096
        bits = int((D*log_base).floor().unique_fmpz())+1
        assert D*log_base < bits-1e-6
        print("Index, bits, minimum nontrivial depth", index, bits, bits-33)


def local_checks(base, degree, n, generators, stats):
    order = 2*degree
    totals = [0]*len(generators)
    factors = fmpz(n).factor()
    assert prod(int(q)**e for q, e in factors) == n
    for q, multiplicity in factors:
        q = int(q)
        assert fmpz(q).is_prime() and (q-1) % order == 0
        logs = {pow(base, j, q): j for j in range(order)}
        assert len(logs) == order
        for i, g in enumerate(generators):
            exponent = logs[pow(g, (q-1)//order, q)]
            totals[i] += multiplicity*exponent
    assert all(t % order == 0 for t in totals)
    stats["factored"] += 1
    stats["factored composites"] += len(factors) > 1 or factors[0][1] > 1
    stats["local products"] += len(totals)
    stats["nonzero cancellations"] += sum(t > 0 for t in totals)


def check(degree, k, u, stats):
    base = u << k
    n = base**degree+1
    order = 2*degree
    assert u < 1 << k and u % 2 and u % 3 and k >= order.bit_length()+1
    exponent = (n-1)//order
    assert exponent % order == 0
    generators = [2] + [int(p) for p, _ in fmpz(u).factor()]
    generators.extend(1-pow(base, j, n) for j in range(1, order))
    powers = [powmod(g, exponent, n) for g in generators]
    prime = bool(fmpz(n).is_prime())
    assert not prime or all(x == 1 for x in powers)
    stats["labels"] += 1
    stats["primes"] += prime
    stats["powers"] += len(generators)
    stats["composites passing all"] += not prime and all(x == 1 for x in powers)
    if n.bit_length() <= 64:
        local_checks(base, degree, n, generators, stats)


def reduced():
    stats = Counter()
    for d in range(1, 6):
        for k in (d+3, d+4):
            for u in range(1, min(96, 1 << k), 2):
                if u % 3:
                    check(1 << d, k, u, stats)
    print("Small labels", dict(stats))
    pairs = make_pairs(41, 2, 4, 1, 10*41**2)
    values = [multiplier(pairs, i) for i in range(16)]
    start = max(values).bit_length()
    stats = Counter()
    for degree in (2, 4, 8):
        for k in range(start, start+8):
            for u in values:
                check(degree, k, u, stats)
    print("Four-pair labels", dict(stats))


if __name__ == "__main__":
    production()
    reduced()
