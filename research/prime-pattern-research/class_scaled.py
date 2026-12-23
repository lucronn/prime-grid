"""The 38911 relation scaled to sqrt(N), with held-back exponent controls."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import timed
from class_translate_check import square_masks
from class_translates import check_relations, dependencies
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


WIDTH = 15


def grid(n, k, width):
    t = 1 << ((n-3)//2)
    common = 2*k*t
    shifts = [common*i for i in range(1, width+1)]
    norms = [common*((1+2*k*i*i)*t+i) for i in range(1, width+1)]
    return shifts, norms


def triple(n, k):
    shifts, norms = grid(n, k, 3)
    value = (k << n)-1
    individual = {gcd(value, 2*x+1) for x in shifts} - {1, value}
    square = prod(norms)
    root = isqrt(square)
    if root*root != square:
        return individual, None
    right = prod(2*x+1 for x in shifts)
    pair = gcd(value, 8*root-right), gcd(value, 8*root+right)
    return individual | (set(pair) - {1, value}), pair


def all_shifts(n, k):
    shifts, norms = grid(n, k, WIDTH)
    value = (k << n)-1
    kernel = list(square_masks(norms))
    counts, factors = check_relations((value+1)//4, shifts, norms, kernel)
    individual = {gcd(value, 2*x+1) for x in shifts} - {1, value}
    counts["individual"] = bool(individual)
    counts["new"] = bool(factors and not individual)
    return kernel, counts, factors, individual


def independent(n, k, kernel, pair, individual, primes):
    """Factor the common and primitive parts separately for a smaller sieve."""
    t = 1 << ((n-3)//2)
    common = 2*k*t
    value = (k << n)-1
    shifts, norms = grid(n, k, WIDTH)
    assert norms == [(value+(2*x+1)**2)//4 for x in shifts]
    # Preserve the squareclass without forcing a large trial division bound.
    radical = prod(p for p, power in factor(common, primes) if power % 2)
    small = [radical*(v//common) for v in norms]
    assert max(small) <= primes[-1]**2
    assert set(kernel) == set(dependencies(small, primes))
    assert (7 in kernel) == (pair is not None)
    direct = {gcd(2*k*i*i-1, 2*t+i) for i in range(1, WIDTH+1)}
    assert individual == direct - {1, value}
    for i, x in enumerate(shifts, 1):
        assert gcd(value, 2*x+1) == gcd(2*k*i*i-1, 2*t+i)
    if value == 38911:
        assert pair == (167, 233) and not individual
        assert [v//common for v in norms[:3]] == [25**2, 2*35**2, 19*17**2]


def experiment(exponents, seen):
    times, raw, screened = Counter(), Counter(), Counter()
    with timed(times, "common"):
        base = primes_through(64)
        group = {}
        for n in exponents:
            for k in range(1, 65, 3):
                value = (k << n)-1
                raw["pairs"] += 1
                if value in seen:
                    raw["repeated"] += 1
                    continue
                seen.add(value)
                group[value] = (n, k)
        pool = {v for v in group if all(v % p for p in base)}
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deeper = {v for v in pool if all(v == p or v % p for p in extra)}
    with timed(times, "audit"):
        primes = primes_through(65536)
        labels = {v for v in group if factor(v, primes) == [(v, 1)]}
        assert labels <= pool
    selected = {"uniform": pool, "TF997": deeper, "individual": set(),
                "triple": set(), "all": set()}
    for v, (n, k) in group.items():
        screened_input = v in pool
        with timed(times, "triple" if screened_input else "audit"):
            three, pair = triple(n, k)
        with timed(times, "all" if screened_input else "audit"):
            kernel, counts, factors, individual = all_shifts(n, k)
        with timed(times, "audit"):
            independent(n, k, kernel, pair, individual, primes)
            counts["triple square"] = pair is not None
            counts["triple eliminated"] = bool(three)
            raw.update(counts)
            if screened_input:
                screened.update(counts)
                if not three:
                    selected["triple"].add(v)
                if not individual and not factors:
                    selected["all"].add(v)
                if factors or individual:
                    print("TF64 removal", n, k, v, "triple gcds", pair, "kernel", kernel,
                          "product factors", sorted(factors), "individual", sorted(individual),
                          "also TF997", v not in deeper)
        if screened_input:
            with timed(times, "individual"):
                t = 1 << ((n-3)//2)
                keep = all(gcd(2*k*i*i-1, 2*t+i) in (1, v) for i in range(1, WIDTH+1))
                if keep:
                    selected["individual"].add(v)
            assert keep == (not individual)
    print("exponents", exponents, "raw", dict(raw), "TF64", dict(screened))
    for name, keep in selected.items():
        with timed(times, name):
            positive = {v for v in keep if prove(*group[v])}
            assert all(replay(*group[v]) for v in positive)
        assert positive == labels
        print(name, "tested, primes, lift, beyond TF997, seconds", len(keep), len(positive),
              len(pool)/len(keep), len(deeper-keep), times[name]+times["common"])
    print("common, separate audit seconds", times["common"], times["audit"])


if __name__ == "__main__":
    seen = set()
    experiment(range(7, 16, 2), seen)
    experiment(range(17, 24, 2), seen)
