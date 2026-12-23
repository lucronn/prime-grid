"""Primitive Gaussian ray readout, quartic sign and limits of the local angle."""
from collections import Counter, defaultdict
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_parallel_sqjointmarks import J, direct_marks, remove_cubes
from grid_parallel_sqjointternary import cone, fit, weights
from grid_parallel_sqphase import step, words
from grid_strip_holdout import small_primes


def ray_base(norm):
    """Remove every exact perfect power without factoring the norm."""
    value = fmpz(norm)
    assert value % 24 == 5
    while value.is_perfect_power():
        for prime in small_primes(value.bit_length()):
            root = value.root(prime)
            if root**prime == value:
                value = root
                break
        else:
            raise AssertionError("Missing perfect-power exponent")
    return int(value)


def ray_norm(x, y):
    scale = gcd(x, y)
    return (x//scale)**2+(y//scale)**2


def read(pairs):
    result = set()
    for x, y in pairs:
        result.symmetric_difference_update([ray_base(ray_norm(x, y))])
    return result


def angle_test(depth, w):
    t, x, y = w
    sign = (-1)**depth*int(fmpz(6).jacobi(abs(t)))
    assert (2*x+sign*y) % 8 == 0
    return sign


def orientations():
    """Certify the sign at every depth by closure of the walk modulo 24."""
    frontier = {(0, (1, 1, 22))}
    seen = set()
    while frontier:
        parity, w = frontier.pop()
        angle_test(parity, w)
        seen.add((parity, w))
        for i in range(3):
            nxt = tuple(v % 24 for v in step(w, i))
            pair = 1-parity, nxt
            if pair not in seen:
                frontier.add(pair)
    print("Closed signed states", len(seen))
    assert pow(3, J, 4) == 3
    # Prime counts for the two possible quartic signs in the same residue class.
    signs = Counter()
    for p in small_primes(100_000):
        if p % 24 == 5:
            value = pow(6, (p-1)//4, p)
            assert value in (1, p-1)
            signs[1 if value == 1 else -1] += 1
    print("Primes 5 mod 24 by quartic sign", signs)
    return seen


def target_signs():
    primes = list(small_primes(25_000))
    assert 25_000**3 > 2*3**27
    fresh = remove_cubes(direct_marks(27, primes), direct_marks(9, primes))
    signed = np.where(fresh % 3 == 1, fresh, -fresh)
    counts = np.bincount(signed % 8)[1::2]
    assert counts.tolist() == [39_483, 39_349, 39_330, 39_120]
    print("Signed t mod 8, nonfourth, fourth", counts.tolist(), counts[:2].sum(), counts[2:].sum())


def individual():
    labels = marks = nonsimple = representations = 0
    for e in range(1, 18, 2):
        total = 2*3**e
        circles = defaultdict(list)
        for w in words(e//2):
            t, x, y = w
            assert t*t+x*x+y*y == total and x % 2 and not y % 2
            assert all(v % 3 == 1 for v in w)
            angle_test(e//2, w)
            circles[abs(t)].append((x, y))
            representations += 1
        found = set()
        for t in range(1, isqrt(total)+1, 2):
            if t % 3 == 0:
                continue
            labels += 1
            n = total-t*t
            odd = [(int(p), k) for p, k in fmpz(n).factor() if k % 2]
            selected = len(odd) == 1 and odd[0][1] % 4 == 1
            pairs = circles[t]
            assert read(pairs) == ({odd[0][0]} if selected else set())
            if selected:
                marks += 1
                prime = odd[0][0]
                assert prime not in found
                found.add(prime)
                assert min(ray_norm(x, y) for x, y in pairs) == prime
                nonsimple += prime < n
                sign = (-1)**(e//2)*int(fmpz(6).jacobi(t))
                assert pow(6, (prime-1)//4, prime) == sign % prime
                u = t if t % 3 == 1 else -t
                r = 3**(e//2)
                root = u*pow(r, -1, prime) % prime
                assert root*root % prime == 6 % prime
                side = (-1)**(e//2)*int(fmpz(2).jacobi(abs(u+2*r)))
                assert fmpz(2+root).jacobi(prime) == side
                assert fmpz(2-root).jacobi(prime) == -side
        assert read(pair for pairs in circles.values() for pair in pairs) == found
    print("Labels, representations, marks, s>1", labels, representations, marks, nonsimple)
    for n, expected in ((5**3, set()), (5**5, {5}), (5*29**2, {5}), (5*29*53, set())):
        pairs = []
        for x in range(1, isqrt(n)+1, 2):
            y = isqrt(n-x*x)
            if y*y+x*x == n:
                pairs.append((x, y))
        assert read(pairs) == expected
        print("Power control, primitive norms, readout", n, sorted(ray_norm(*w) for w in pairs), expected)


def collision():
    modulus = 256*27
    total = 2*3**27
    for w, p, s in (((-1_714_175, 2_710_855, -2_228_018), 12_312_799_039_349, 1),
                    ((-3_186_431, 1_390_663, -1_778_738), 2_757_086_237, 43)):
        t, x, y = w
        assert tuple(z % modulus for z in w) == (1, 1351, 4558)
        assert total-t*t == x*x+y*y == p*s*s and gcd(x, y) == s
        assert fmpz(p).is_prime() and (s == 1 or (fmpz(s).is_prime() and s % 4 == 3))
        assert angle_test(13, w) == -1 and pow(6, (p-1)//4, p) == p-1
        print("Collision: p, s, mod 16, mod 9", p, s, p % 16, p % 9)


def constrained_fiber(allowed):
    """The older missing-direction control with the additional low angle fixed."""
    modulus = 128
    roots = {x*x % (2*modulus): x for x in range(1, modulus, 4)}
    fiber = []
    for t in range(1, modulus, 2):
        x = roots[(2*3**27-4-t*t) % (2*modulus)]
        if t % 8 in (5, 7):
            x = -x
        assert x % 8 == (1, 5, 3, 7)[(t % 8)//2]
        fiber.append((t, x, 2))
    for i in range(3):
        for j in range(3):
            out = [step(step(w, i), j) for w in fiber]
            for coord in (0, 1):
                assert len({w[coord] % modulus for w in out}) == modulus//2
    points, ids, moves, turns = cone()
    poly = fit(moves, turns)
    target = np.array([{1: 1, 28: 2, 55: 4}.get(t, 0) for t, x, y in points], dtype=np.uint8)
    state = target[turns] ^ target[turns[turns]]
    values = target.copy()
    for bit in weights(poly, 1):
        if bit:
            values ^= state
        state = state[moves[0]] ^ state[moves[1]] ^ state[moves[2]]
    table = np.zeros((3, 3), dtype=np.uint8)
    for i, j in np.ndindex(table.shape):
        t, x = 1+27*i, 4+27*j
        y = next(y for y in range(1, 81, 3) if (t, x, y) in ids)
        table[i, j] = values[ids[t, x, y]] ^ values[ids[x, t, y]]
        for a, b, c in fiber:
            w = tuple(v+modulus*((r-v)*pow(modulus, -1, 81) % 81)
                      for v, r in zip((a, b, c), (t, x, y)))
            assert (sum(v*v for v in w)-2*3**27) % (modulus*81) == 0
            for triple in (w, (w[1], w[0], w[2])):
                angle_test(13, triple)
                assert (1, tuple(v % 24 for v in triple)) in allowed
    assert table.tolist() == [[7, 4, 1], [2, 7, 1], [2, 4, 7]]
    changes = [int(table[0, 0]^table[1, 0]^table[0, j]^table[1, j]) for j in (1, 2)]
    assert changes == [6, 5]
    print("Paired direction table, changes", table.tolist(), changes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    allowed = orientations()
    target_signs()
    individual()
    collision()
    constrained_fiber(allowed)
    print("CPU seconds", round(process_time()-started, 4))
