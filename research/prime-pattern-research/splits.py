"""Constructive Euclidean split witnesses and direct dictionary controls."""

from collections import Counter
from math import gcd, prod

from binary_rank import BASE, label, prime_certificate, timed
from overlap_check import factor
from structure import primes_through


def pivot(n, c, i, width):
    """Return j, r, the Euclidean split path, and any nonunit obstruction."""
    previous, remainder = n, i
    last, j = 0, 1
    path = []
    while c*remainder >= width*n:
        quotient, following = divmod(previous, remainder)
        previous, remainder = remainder, following
        last, j = j, quotient*j+last
        bad = gcd(j, n)
        if bad != 1:
            return j, remainder, path, bad
        path.append((j*previous, last*remainder))
    return j, remainder, path, 1


def splits(n, c, i, width):
    """Exact ci/[ci]_n as split ratios, or a proper factor of n."""
    rows = []
    reciprocal = False
    depth = 0
    while c > 1:
        depth += 1
        j, r, local, bad = pivot(n, c, i, width)
        if bad != 1:
            return [], depth, bad
        assert j < c and (width == 1 or 2*j <= c)
        odd = len(local) % 2
        z = c*r % n
        if c*r > n:
            pair = (c*r, n-z)
            if pair[0] % 2 == 0:
                pair = (pair[0]//2, pair[1]//2)
            local.extend((pair, (n-z, z)))
        if odd:
            local.append((z, n-z))
        rows.extend(((b, a) for a, b in local) if reciprocal else local)
        reciprocal = not reciprocal
        c, i = j, (c*i) % n
    return rows, depth, 1


def product_controls():
    totals = {w: Counter() for w in (1, 2)}
    good = 0
    for n in (19, 31, 35, 49, 55, 61, 85):
        units = [x for x in range(1, n) if gcd(x, n) == 1]
        for c in units:
            if c > 1 and len(units) == n-1:
                accepted = set()
                for j in range(1, c//2+1):
                    for r in range(1, n//c+1):
                        if gcd(j, r) > 1:
                            continue
                        i = r*pow(j, -1, n) % n
                        assert i not in accepted
                        accepted.add(i)
                        assert 2*pivot(n, c, i, 1)[0] <= c
                assert 18*len(accepted) > n
                good += len(accepted)
            for i in units:
                for width, counts in totals.items():
                    rows, depth, bad = splits(n, c, i, width)
                    counts["pairs"] += 1
                    if bad != 1:
                        assert 1 < bad < n and n % bad == 0
                        counts["factor exits"] += 1
                        continue
                    assert all(0 < a and 0 < b and (a+b) % n == 0
                               and a+b <= width*n and gcd(a*b, n) == 1 for a, b in rows)
                    top = prod(a for a, b in rows)
                    bottom = prod(b for a, b in rows)
                    assert top*(c*i % n) == bottom*c*i and len(rows) % 2 == 0
                    if width == 2:
                        assert depth < c.bit_length()
                    counts["products"] += 1
                    counts["splits"] += len(rows)
                    counts["2N splits"] += sum(a+b == 2*n for a, b in rows)
                    counts["max depth"] = max(counts["max depth"], depth)
                    counts["max splits"] = max(counts["max splits"], len(rows))
    print("strict halving pivots", good)
    for width, counts in totals.items():
        print("width", width, dict(counts))


def endpoints(s):
    return sorted(set(range(1, 2*s+1)).union(2**j for j in range(2*s)))


def valuation_row(pair, primes):
    top, bottom = pair
    row = Counter(dict(factor(top, primes)))
    row.subtract(dict(factor(bottom, primes)))
    return {p: e for p, e in row.items() if e}


def witness(rows, h):
    """Find odd signed coefficients annihilating the rows modulo 2^h."""
    # At a unit pivot every annihilating combination has zero pivot
    # coefficient after elimination. At even columns divide the modulus.
    modulus = 2**h
    basis = [(row.copy(), {i: 1}) for i, row in enumerate(rows)]
    while modulus > 1 and basis:
        pivot = next(((i, p) for i, (row, _) in enumerate(basis)
                      for p, e in row.items() if e % 2), None)
        if pivot is None:
            basis = [({p: e//2 for p, e in row.items()}, weights) for row, weights in basis]
            modulus //= 2
            continue
        i, column = pivot
        lead, changes = basis.pop(i)
        inverse = pow(lead[column], -1, modulus)
        for row, weights in basis:
            multiplier = row.get(column, 0)*inverse % modulus
            if multiplier:
                for p, e in lead.items():
                    row[p] = (row.get(p, 0) - multiplier*e) % modulus
                for index, weight in changes.items():
                    weights[index] = (weights.get(index, 0) - multiplier*weight) % (2**h)
    return next((weights for _, weights in basis if sum(weights.values()) % 2), None)


def verify(n, s, proof, primes):
    sums = Counter()
    for (a, b), weight in proof.items():
        assert a+b in (n, 2*n) and min(a, b) > 0 and gcd(a*b, n) == 1
        for p, e in valuation_row((a, b), primes).items():
            sums[p] += e*weight
    assert sum(proof.values()) % 2
    assert all(value % (2**(s-1)) == 0 for value in sums.values())


def direct(n, s, primes):
    pairs = [(a, n-a) for a in endpoints(s)]
    assert all(gcd(a, n) == 1 for a, b in pairs)
    rows = [valuation_row(pair, primes) for pair in pairs]
    weights = witness(rows, s-1)
    if weights is None:
        return False
    proof = {pairs[i]: weight for i, weight in weights.items()}
    verify(n, s, proof, primes)
    return True


def translate(n, s, primes):
    """Expand a known Proth proof, merging repeated rows and reducing weights."""
    base = prime_certificate(n, 1)
    exponent = (n-1)//2
    residue = base
    proof = Counter()
    used = 0
    for digit in bin(exponent)[3:]:
        proof = Counter({pair: 2*weight for pair, weight in proof.items()})
        for right in ((residue, base) if digit == "1" else (residue,)):
            rows, _, bad = splits(n, residue, right, 2)
            assert bad == 1
            used += len(rows)
            for a, b in rows:
                if a < b:
                    proof[a, b] += 1
                else:
                    proof[b, a] -= 1
            residue = residue*right % n
    assert residue == n-1
    proof[1, n-1] -= 1
    d = 2**(s-1)
    reduced = {pair: weight % d for pair, weight in proof.items() if weight % d}
    verify(n, s, reduced, primes)
    return used+1, reduced


def compare():
    totals = Counter()
    costs = Counter()
    for s in (5, 6, 7, 9, 10, 11):
        d = 2**s
        with timed(costs, "TF23"):
            raw = [d*k+1 for k in range(d//2+1, d, 2)]
            pool = [n for n in raw if all(n % p for p in BASE if p <= 23)]
        with timed(costs, "TF97"):
            deep = [n for n in pool if all(n % p for p in BASE if p > 23)]
        with timed(costs, "fixed splits"):
            primes = primes_through(2*d)
            selected = [n for n in pool if direct(n, s, primes)]
        truth = {n for n in raw if all(n % p for p in primes if p*p <= n)}
        assert set(selected) <= truth <= set(deep)
        for name, inputs in (("uniform", pool), ("deep", deep), ("direct", selected)):
            with timed(costs, name):
                evidence = label(inputs, 1, s, Counter())
            assert {n for n, w in zip(inputs, evidence) if w < 0} == truth.intersection(inputs)
        with timed(costs, "translation and verification"):
            for n in sorted(truth):
                generated, reduced = translate(n, s, primes)
                totals["translated rows"] += generated
                totals["distinct reduced rows"] += len(reduced)
        totals.update(raw=len(raw), survivors=len(pool), deep=len(deep),
                      primes=len(truth), selected=len(selected))
        print("s, TF23, primes, fixed witnesses", s, len(pool), len(truth), selected)
    print("split search", dict(totals))
    print("seconds including generation, proof and replay", {
        "uniform": costs["TF23"] + costs["uniform"],
        "deep": costs["TF23"] + costs["TF97"] + costs["deep"],
        "direct": costs["TF23"] + costs["fixed splits"] + costs["direct"],
        "known proof translation": costs["translation and verification"],
    })


if __name__ == "__main__":
    product_controls()
    compare()
