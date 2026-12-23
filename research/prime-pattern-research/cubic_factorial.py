"""Independent h=1 reduction, exact first crossing and corrected selector controls."""

from collections import Counter
from math import comb, gcd, isqrt
from random import Random

from binary_rank import timed
from cubic_unit import local_bit, select
from dyadic import N_BITS, prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def norm(a, b, d, c):
    return a**3+c*b**3+c*c*d**3-3*c*a*b*d


def reduced(n, c, length=None):
    """Attempt the binary schedule keeping just the coefficients of 1, X, X^2."""
    a, b, d = 0, 1, 0
    m = 1
    if length is None:
        length = n
    for bit in bin(length)[3:]:
        u = (a-m*b+m*m*d) % n
        v = (b-2*m*d) % n
        a, b, d = ((a*u+c*(b*d+d*v)) % n,
                   (a*v+b*u+c*d*d) % n, (a*d+b*v+d*u) % n)
        m *= 2
        if bit == "1":
            a, b, d = (c*d-m*a) % n, (a-m*b) % n, (b-m*d) % n
            m += 1
    assert m == length
    return gcd(norm(a, b, d, c), n) == 1


def falling(m):
    poly = [1]
    for j in range(m):
        poly = [a-j*b for a, b in zip([0]+poly, poly+[0])]
    return poly


def translated(factorial, h, m, c):
    """Evaluate the truncated monomials at X-m over the integers with X^3=c."""
    row = [0]*(3*h)
    for i, coefficient in enumerate(factorial):
        q, b = divmod(i, 3)
        for j in range(min(q+1, h)):
            weight = coefficient*comb(q, j)*c**(q-j)
            for u in range(j+1):
                row[3*u+b] += weight*comb(j, u)*(-c)**(j-u)
    a, b, d = 0, 0, 0
    for entry in reversed(row):
        a, b, d = entry+c*d-m*a, a-m*b, b-m*d
    return a, b, d


def crossing():
    counts = Counter()
    samples = []
    for h in range(1, 7):
        for m in range(3*h, 6*h):
            poly = falling(m)
            real = missed = 0
            for r in range(m, 2*m):
                c = r**3
                a, b, d = translated(poly, h, m, c)
                value = norm(a, b, d, c)
                assert abs(value) < (5*m)**(3*m)
                real += a+b*r+d*r*r == 0
                missed += value != 0
                if value and m == 3*h and missed == 1:
                    samples.append((h, m, r))
            assert real <= m-h and 2*missed >= h
            counts.update({"lengths": 1, "cubes": m, "misses": missed, "real hits": real})
    largest = 6*750_000
    assert (5*largest)**2 < 2**49 and 3*largest*49 < 2*N_BITS
    print("first crossing", dict(counts), "examples (h,m,r)", samples)


def small():
    counts = Counter()
    primes = primes_through(16)
    for n in range(5, 128, 2):
        parts = factor(n, primes)
        for c in range(n):
            actual = reduced(n, c)
            truth = local_bit(parts, c)
            assert actual or not truth
            counts["tests"] += 1
            counts["units"] += truth
            counts["spurious"] += actual and not truth
    assert counts == {"tests": 4092, "units": 628, "spurious": 978}
    assert 4**3 % 13 == 12 and reduced(13, 12, 6) and not reduced(13, 12)
    print("independent closed update", dict(counts))


def all_three(n, words, query, counts):
    for word in words[:8]:
        a = word % n
        if query(a):
            break
    else:
        counts["no anchor"] += 1
        return False
    for word in words[8:]:
        b = word % n or 1
        ab = a*b % n
        counts["products"] += 2
        if sum(query(c) for c in (b, ab, a*ab % n)) != 2:
            return False
    return True


def compare():
    times = Counter()
    with timed(times, "common"):
        candidates = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        base = primes_through(64)
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(times, "labels"):
        primes = primes_through(isqrt(max(pool)))
        labels = {v: factor(v, primes) for v in pool}
        positive = [v for v in pool if labels[v] == [(v, 1)]]
    kept = {"uniform": pool}
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    for method in ("exact", "reduced", "constant", "reduced-full", "constant-full"):
        counts = Counter()
        transcript = []
        with timed(times, method):
            rng = Random(20261216)
            words = [rng.getrandbits(192) for _ in range(28)]
            if method == "exact":
                primes = primes_through(isqrt(max(pool)))
            kept[method] = []
            for v in pool:
                if method == "exact":
                    parts = factor(v, primes)

                def query(c):
                    if method == "exact":
                        answer = local_bit(parts, c)
                    elif method.startswith("reduced"):
                        answer = reduced(v, c)
                    else:
                        answer = True
                    transcript.append((v, c, answer))
                    return answer

                decision = all_three if method.endswith("-full") else select
                if decision(v, words, query, counts):
                    kept[method].append(v)
        with timed(times, "diagnostics"):
            for v, c, observed in transcript:
                target = local_bit(labels[v], c)
                counts["spurious"] += observed and not target
                counts["lost"] += target and not observed
                if observed and not target and v in positive:
                    counts["wrong on primes"] += 1
            for v in pool:
                first = next((c for w, c, bit in transcript if v == w and bit), None)
                if first is not None and not local_bit(labels[v], first):
                    counts["false anchors"] += 1
            if method == "reduced":
                print("127 transcript (c, bit, truth)",
                      [(c, int(bit), int(local_bit(labels[v], c)))
                       for v, c, bit in transcript if v == 127])
        print(method, "calls", len(transcript), dict(counts))
    for name, selected in kept.items():
        with timed(times, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == [v for v in positive if v in selected]
        recall = len(hits)/len(positive)
        lift = recall*len(pool)/len(selected) if selected else None
        print(name, "tests, primes, recall, lift, misses, ms", len(selected), len(hits),
              recall, lift, sorted(set(positive)-set(hits)), 1000*(times["common"]+times[name]))
    print("diagnostics and labels ms", 1000*times["diagnostics"], 1000*times["labels"])


if __name__ == "__main__":
    small()
    crossing()
    compare()

