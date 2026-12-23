"""Check split-prime quartic filtering on individual inputs and clipped product grids."""

from collections import Counter
from math import gcd, isqrt
from random import Random

import numpy as np
from flint import fmpz

from gfn_gaussian_conjugate import CUT, HIGH, LOW, M, root


def gaussian_square(a, b, q, m):
    for _ in range(m.bit_length()-1):
        a, b = (a*a-b*b) % q, 2*a*b % q
    return a, b


def targets(m, h, a, b, q, j):
    """Use direct Gaussian squaring for the control and scalar powers for the gate."""
    k = (q-1)//(4*m)
    f = pow(2, h*m//2, q)
    x, y = gaussian_square(a, b, q, m)
    direct = {s for s in (-1, 1) if ((f*x)**2+(f*y+s)**2) % q == 0}
    hits = set()
    costs = Counter(pairs=1, hits=len(direct))
    for orientation in (1, -1):
        z = pow(1+j, h, q)*(a+orientation*b*j) % q
        if not z:
            costs["zero"] += 1
            continue
        costs["powers"] += 1
        tag = pow(z, (q-1)//4, q)
        costs["quadratic"] += tag*tag % q == pow(-1, k, q)
        signs = [s for s in (-1, 1) if tag == pow(-s*orientation*j, k, q)]
        if signs:
            costs["quartic"] += 1
            value = pow(z, m, q)
            hits.update(s for s in signs if (value+s*orientation*j) % q == 0)
    assert hits == direct
    return costs


def points():
    rng = Random(20261221590)
    seen = set()
    while len(seen) < 1024:
        a = rng.randrange(2, isqrt(HIGH)+1)
        b = rng.randrange(1, isqrt(HIGH)+1)
        if b < a and LOW <= a*a+b*b <= HIGH and (a % 3 or b % 3):
            seen.add((a, b))
    return sorted(seen)


def individual():
    for m, a0 in ((256, 49), (512, 57), (M, 0)):
        positions = range(128, 256) if m == M else range(1, 65536//(4*m)+1)
        primes = [q for k in positions if fmpz(q := 1+4*m*k).is_prime()]
        roots = [(q, root(q)) for q in primes]
        panel = points() if m == M else [(a, b) for a in range(a0, a0+8)
                                         for b in range(1, a) if a % 3 or b % 3]
        costs = Counter()
        for a, b in panel:
            h = 53
            if m != M:
                bound = (1+(a*a+b*b)**(m//2))**2
                h = (bound.bit_length()+m//2-1)//(m//2)
                assert 2**((h-1)*m//2) <= bound < 2**(h*m//2)
            for q, j in roots:
                costs.update(targets(m, h, a, b, q, j))
        for q, j in roots:
            assert targets(m, 53, j, 1, q, j)["zero"] == 1
        print("Panel m, primes, counts", m, len(primes), costs)


def split_positions():
    rng = Random(20261221591)
    seen = set()
    for first, last in ((2**21, 2**22), (2**41, 2**42), (2**59, 5*2**57)):
        for odd in (0, 1):
            for _ in range(2):
                while True:
                    k = rng.randrange(first+odd, last, 2)
                    q = 1+4*M*k
                    if q not in seen and fmpz(q).is_prime():
                        seen.add(q)
                        yield first.bit_length()-1, k, q
                        break


def primary(q):
    """Find the primary Gaussian factor of q over a selected square root of -1."""
    a, b = q, root(q)
    while b*b > q:
        a, b = b, a % b
    s, t = b, isqrt(q-b*b)
    if t % 2:
        s, t = t, s
    if (s+t) % 4 != 1:
        s, t = -s, -t
    j = -s*pow(t, -1, q) % q
    assert s*s+t*t == q and s % 2 and (s+t) % 4 == 1 and (j*j+1) % q == 0
    return s, t, j


def unit(x, j, p):
    if x == 1:
        return 0
    if x == j:
        return 1
    if x == p-1:
        return 2
    assert x == p-j
    return 3


def tag(a, b, s, t, ramified):
    """The unit associate for each odd generator has trivial quartic tag at q."""
    p = a*a+b*b
    if p == 2:
        return ramified
    if b:
        i = -a*pow(b, -1, p) % p
        return unit(pow(s+t*i, (p-1)//4, p), i, p)
    p = a
    x, y = 1, 0
    u, v = s % p, t % p
    e = (p*p-1)//4
    while e:
        if e & 1:
            x, y = (x*u-y*v) % p, (x*v+y*u) % p
        u, v = (u*u-v*v) % p, 2*u*v % p
        e >>= 1
    return [(1, 0), (0, 1), (p-1, 0), (0, p-1)].index((x, y))


def ray(x, y, width):
    """Direction modulo rotations by pi/4 and rational scaling."""
    if not x or not y or x == y:
        return width
    if y >= x:
        x, y = x+y, y-x
    d = gcd(x, y)
    return x//d*width+y//d


class Axis:
    def __init__(self, bound):
        self.points = sorted((x*x+y*y, x, y) for x in range(1, isqrt(bound)+1)
                             for y in range(isqrt(bound-x*x)+1) if x % 3 or y % 3)
        lookup = {(x, y): i for i, (_, x, y) in enumerate(self.points)}
        parent = {}
        self.primes = []
        for i, (p, x, y) in enumerate(self.points[1:], 1):
            if i in parent:
                continue
            self.primes.append(i)
            if p*p > bound:
                continue
            for j, (n, a, b) in enumerate(self.points[1:], 1):
                if p*n > bound:
                    break
                u, v = a*x-b*y, a*y+b*x
                if u <= 0:
                    u, v = v, -u
                parent[lookup[u, v]] = i, j
        self.steps = [(index, *parent[index]) for index in sorted(parent)]
        self.sample = Random(20261221592).sample(sorted(parent), min(512, len(parent)))
        self.n = np.array([n for n, _, _ in self.points], dtype=np.int64)
        self.ray = np.array([ray(x, y, bound+1) for _, x, y in self.points])
        self.opposite = np.array([ray(y, x, bound+1) for _, x, y in self.points])
        self.bound = bound

    def tags(self, q):
        s, t, j = primary(q)
        ramified = unit(pow(2, (q-1)//8, q), j, q)
        values = [0]*len(self.points)
        for i in self.primes:
            _, a, b = self.points[i]
            values[i] = tag(a, b, s, t, ramified)
        for index, first, second in self.steps:
            values[index] = (values[first]+values[second]) % 4
        for i in self.primes+self.sample:
            _, x, y = self.points[i]
            assert pow(x+y*j, (q-1)//4, q) == pow(j, values[i], q)
        return np.array(values), ramified

    def limits(self, low, high):
        lower = (low+self.n-1)//self.n
        upper = high//self.n
        self.left = np.searchsorted(self.n, lower)
        self.right = np.searchsorted(self.n, upper, side="right")
        self.right = np.maximum(self.left, self.right)
        width = self.bound+1
        keys = self.ray*width+self.n
        self.order = keys.argsort()
        forbidden = self.opposite*width
        keys = keys[self.order]
        self.start = np.searchsorted(keys, forbidden+np.minimum(lower, width))
        self.stop = np.searchsorted(keys, forbidden+np.minimum(upper, self.bound), side="right")
        self.stop = np.maximum(self.start, self.stop)

    def counts(self, labels, desired, modulus):
        labels = labels % modulus
        wanted = (desired-labels) % modulus
        degree = np.zeros(len(labels), dtype=np.int64)
        for color in range(modulus):
            mask = labels == color
            total = np.cumsum(np.r_[False, mask])
            bad = np.cumsum(np.r_[False, mask[self.order]])
            valid = total[self.right]-total[self.left]-bad[self.stop]+bad[self.start]
            degree[wanted == color] = valid[wanted == color]
        assert degree.min() >= 0
        return int(degree.sum()), int((degree > 0).sum())


def controls():
    graph = Axis(71)
    for low, high in ((10, 160), (310, 612), (802, 908)):
        graph.limits(low, high)
        for q in (97, 193, 257):
            values, _ = graph.tags(q)
            for modulus in (1, 2, 4):
                for desired in range(modulus):
                    vertices = edges = 0
                    for i, (r, x, y) in enumerate(graph.points):
                        degree = 0
                        for j, (s, a, b) in enumerate(graph.points):
                            if low <= r*s <= high and (values[i]+values[j]-desired) % modulus == 0:
                                u, v = x*a-y*b, x*b+y*a
                                degree += int(u*v != 0 and abs(u) != abs(v))
                        vertices += degree > 0
                        edges += degree
                    assert graph.counts(values, desired, modulus) == (edges, vertices)


def main():
    individual()
    controls()
    positions = list(split_positions())
    print("k positions", [k for _, k, _ in positions])
    for bound in (CUT, 50_000):
        graph = Axis(bound)
        graph.limits(LOW, HIGH)
        print("Axis cap, generators, composites", bound, len(graph.primes), len(graph.steps))
        result = Counter()
        for band, k, q in positions:
            values, ramified = graph.tags(q)
            desired = k-53*ramified
            for method, modulus in (("all", 1), ("quadratic", 2), ("quartic", 2 if k % 2 else 4)):
                # Both target signs give one parity for odd k, one quartic value otherwise.
                edges, active = graph.counts(values, desired, modulus)
                result[band, method, "edges"] += edges
                result[band, method, "vertices"] += active
            print("Band, parity, projected edges, active vertices", band, k % 2, edges, active)
        for band in (21, 41, 59):
            print("Band and totals", band, {key[1:]: value for key, value in result.items() if key[0] == band})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable tag checks")
    main()
