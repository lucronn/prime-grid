"""Adaptive affine prime towers in a residue model and tiny exact Pocklington panels."""

from collections import defaultdict
from decimal import Decimal as D, ROUND_CEILING, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random
from time import process_time


def local(form, point, q):
    return (form[-1] + sum(a*x for a, x in zip(form[:-1], point, strict=True))) % q


def minor(a, b):
    return next(a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(len(a)), 2)
                if a[i]*b[j] != a[j]*b[i])


def transcript(primes, dimension):
    """Compare exact adaptive transcripts on the full product space to local bounds."""
    forms = [(1, 0), (2, 1), (2, -1), (4, 3), (4, -1), (8, 7), (10, 11)]
    if dimension == 2:
        forms = [(a, 0, b) for a, b in forms]+[(1, 1, 1), (1, -1, 1), (0, 1, 2)]
    assert all(minor(a, b) != 0 for a, b in combinations(forms, 2))
    domains = [list(product(range(q), repeat=dimension)) for q in primes]
    words = list(product(*domains))
    index = range(len(primes))
    responses = {}
    for a in forms:
        hits = [set(point for point in domain if not local(a, point, q))
                for domain, q in zip(domains, primes, strict=True)]
        responses[a] = [next(((i, word[i]) for i in index if word[i] in hits[i]), None)
                        for word in words]
    baseline = prod(F(q-1, q) for q in primes)
    tree = [([], list(range(len(words))))]
    seen = checks = forced = tighter = 0
    for depth in range(4):
        children = []
        for history, ids in tree:
            seen += 1
            prev = [a for a, _ in history]
            choices = []
            for a in forms:
                if a in prev:
                    continue
                actual = F(sum(responses[a][i] is None for i in ids), len(ids))
                cap = baseline
                exact = F(1)
                for j, q in enumerate(primes):
                    reveals = {y[1] for _, y in history if y is not None and y[0] == j}
                    misses = [b for b, y in history if y is None or j < y[0]]
                    available = [u for u in domains[j] if (not reveals or u in reveals)
                                 and all(local(b, u, q) for b in misses)]
                    assert available
                    survival = F(sum(local(a, u, q) != 0 for u in available), len(available))
                    exact *= survival
                    generic = not reveals and next(x for x in a[:-1] if x) % q
                    if generic and all(minor(a, b) % q for b in prev):
                        ratio = 1+F(depth, q*(q-1)) if dimension > 1 else F(1)
                    else:
                        ratio = F(q, q-1)
                    assert survival <= F(q-1, q)*ratio
                    cap *= ratio
                assert exact == actual <= cap
                checks += 1
                forced += actual == 1
                tighter += actual < cap
                choices.append((actual, a))
            best = forms[0] if depth == 0 else max(choices)[1]
            groups = defaultdict(list)
            for i in ids:
                groups[responses[best][i]].append(i)
            children.extend((history+[(best, y)], subset) for y, subset in groups.items())
        tree = children
        assert sum(len(ids) for _, ids in tree) == len(words)
    # Reusing an observed survivor would invalidate a generic fresh-form bound.
    survivors = [i for i, outcome in enumerate(responses[forms[0]]) if outcome is None]
    assert survivors and all(responses[forms[0]][i] is None for i in survivors)
    assert baseline*prod(1+F(1, q*(q-1)) for q in primes) < 1
    print("dimensions, worlds, histories, candidate checks, forced, strict",
          dimension, len(words), seen, checks, forced, tighter)


def primes_to(n):
    flags = bytearray(b"\x01")*(n+1)
    flags[0:2] = b"\x00\x00"
    for a in range(2, isqrt(n)+1):
        if flags[a]:
            flags[a*a::a] = bytes((n-a*a)//a+1)
    return [i for i, flag in enumerate(flags) if flag]


def trial(n, primes):
    for q in primes:
        if q*q > n:
            return True
        if n % q == 0:
            return False
    assert (primes[-1]+1)**2 > n
    return True


def proof(n, p, a):
    assert n == 2*a*p+1 and p*p > n
    for w in range(2, n):
        x = pow(w, 2*a, n)
        if pow(x, p, n) != 1:
            return False, w
        g = gcd(x-1, n)
        if g == 1:
            return True, w
        if g < n:
            return False, w
    raise ArithmeticError("no witness")


def panel(b, s, primes):
    clock = process_time()
    small = [q for q in primes if q <= 13]
    extra = [q for q in primes if 13 < q <= 511]
    scores = {}
    for a in range(128, 256):
        special = [q for q in extra if a*(2*s*a+1) % q == 0]
        scores[a] = prod((F(q-2, q-3) for q in special), start=F(1))
    feature = process_time()-clock
    clock = process_time()
    for a in scores:
        for q in (17, 19, 23, 29, 31, 37, 127, 257, 509):
            prior = {0, -s*pow(2, -1, q) % q}
            kills = sum((2*a*(2*x+s)+1) % q == 0 for x in range(q) if x not in prior)
            assert kills == int(a*(2*s*a+1) % q != 0)
    validation = process_time()-clock
    clock = process_time()
    anchors = []
    for x in range(2**b+1, 2**b+4096, 2):
        p = 2*x+s
        if trial(x, primes) and trial(p, primes):
            survivors = [a for a in scores if all((2*a*p+1) % q for q in small)]
            anchors.append((x, p, survivors))
    setup = process_time()-clock
    rows = []
    rank_cost = sieve_cost = proof_cost = label_cost = 0
    rank_test = direct_test = 0
    checks = work = 0
    labels = set()
    for x, p, survivors in anchors:
        clock = process_time()
        def tie(a):
            return (79*a+61*x) % 257

        k = len(survivors)//4
        ranked = sorted(survivors, key=lambda a: (-scores[a], tie(a)))[:k]
        rank_cost += process_time()-clock
        clock = process_time()
        deep = []
        for a in survivors:
            n = 2*a*p+1
            for q in extra:
                checks += 1
                if n % q == 0:
                    break
            else:
                deep.append(a)
        direct = sorted(deep, key=tie)[:k]
        assert k == len(direct) == len(ranked)
        sieve_cost += process_time()-clock
        clock = process_time()
        rank_yes = {a for a in ranked if proof(2*a*p+1, p, a)[0]}
        rank_test += process_time()-clock
        clock = process_time()
        direct_yes = {a for a in direct if proof(2*a*p+1, p, a)[0]}
        direct_test += process_time()-clock
        clock = process_time()
        certified = {}
        for a in survivors:
            n = 2*a*p+1
            assert n not in labels
            labels.add(n)
            certified[a], w = proof(n, p, a)
            work += w-1
        proof_cost += process_time()-clock
        clock = process_time()
        assert all(trial(2*a*p+1, primes) == flag for a, flag in certified.items())
        yes = {a for a, flag in certified.items() if flag}
        assert yes <= set(deep)
        assert rank_yes == yes.intersection(ranked) and direct_yes == yes.intersection(direct)
        label_cost += process_time()-clock
        rows.append((len(survivors), len(yes), k, len(yes.intersection(ranked)),
                     len(yes.intersection(direct)), len(deep)))
    n, hits, k, model, direct, deep = map(sum, zip(*rows, strict=True))
    null = [m*h/c for c, h, m, *_ in rows]
    rng = Random(20261221+2*b+s)
    shuffled = 0
    panels = [(range(c), h, m) for c, h, m, *_ in rows]
    for _ in range(999):
        value = sum(sum(i<h for i in rng.sample(domain, m)) for domain, h, m in panels)
        shuffled += value >= model
    clusters = []
    for _ in range(999):
        sample = rng.choices(range(len(rows)), k=len(rows))
        clusters.append(sum(rows[i][3] for i in sample)/sum(null[i] for i in sample))
    clusters.sort()
    print("panel", b, s, "parents, base13, yes, k, ranked, direct, deep, witnesses, extra checks",
          len(rows), n, hits, k, model, direct, deep, work, checks)
    print("expected, enrichment, cluster95, recall, shuffle, direct enrichment",
          *(round(v, 7) for v in (sum(null), model/sum(null), clusters[24], clusters[974],
                                  model/hits, (shuffled+1)/1000, direct/sum(null))))
    print("cpu s feature, setup, ranking, direct sieve, ranked and direct tests",
          *(round(t, 6) for t in (feature, setup, rank_cost, sieve_cost, rank_test, direct_test)))
    print("cpu s validation, all proofs, trial labels, ranked total, direct total",
          *(round(t, 6) for t in (validation, proof_cost, label_cost,
                                  setup+feature+rank_cost+rank_test, setup+sieve_cost+direct_test)))
    return labels


def scale():
    getcontext().prec = 50
    log2 = D(2).ln()
    log10 = D(10).ln()
    gamma = D("0.5772156649015328606065120900824024310422")
    height = 100_000_020*log10
    second = D("0.00648008869930816857")
    steps = int(99_999_999*log10/log2)
    cost = second*steps/D(31_557_600)
    print("Binary powering products, T4-year proxy", steps, cost)
    for bits in (46, 79):
        threshold = D(2**bits)
        logb = threshold.ln()
        p = gamma.exp()*(logb+1/(2*logb))/(99_999_999*log10)
        for t in (30, 10**9):
            weight = height+t*(2*height+log2)
            y = max(threshold, weight.to_integral_value(rounding=ROUND_CEILING))
            logy = y.ln()
            exposed = (weight/logy+2*t)/y
            ratio = (logy+1/(2*logy))/(logb-1/(2*logb)) if y>threshold else D(1)
            upper = ratio*exposed.exp()
            hazard = p*upper
            attempts = int((-log2/(1-hazard).ln()).to_integral_value(rounding=ROUND_CEILING))
            print("bits, side forms, gain cap, hazard, P13, attempts, optimistic T4-years",
                  bits, t, f"{upper:.19f}", f"{hazard:.12g}", f"{1-(1-hazard)**13:.12g}",
                  attempts, f"{(attempts+1)*cost:.5f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact arithmetic checks")
    transcript((5, 7, 11), 1)
    transcript((5, 7), 2)
    scale()
    primes = primes_to(40_000)
    seen = set()
    for b, sign in ((14, 1), (17, 1), (20, -1)):
        new = panel(b, sign, primes)
        assert not new.intersection(seen)
        seen.update(new)
