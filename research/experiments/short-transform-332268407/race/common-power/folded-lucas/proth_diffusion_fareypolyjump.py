"""Nonlocal polynomial proposals and inverse-image bounds for near idempotents."""

from functools import cache
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareycold import GRID, band, factor


def proper(y, n):
    return 1 < gcd(y, n) < n


def mixed(w, n):
    return w not in (1, n-1) and w*w % n == 1


def predecessor(w, c, n):
    return any(proper(v, n) for v in (w-1, w+1, c*w+1-c, c*w+1+c))


def jump(w, c, n):
    return (w+c*(w*w-1)) % n


def fixed(w, n, states):
    root = mixed(w, n)
    square = bool(factor(n, w, states[w]))
    guard = False
    for c in (1, -1, 2, -2)*8:
        guard |= predecessor(w, c, n)
        v = jump(w, c, n)
        if mixed(v, n):
            assert predecessor(w, c, n)
            root = True
        if v in states and factor(n, v, states[v]):
            square = True
        w = v
    return root, square, guard


def adaptive(w, n):
    # Grant optimal choice of signs by enumerating both continuations.
    layer = {w}
    root, guard, edges = mixed(w, n), False, 0
    for _ in range(8):
        new = set()
        for u in layer:
            for c in (1, -1):
                guard |= predecessor(u, c, n)
                v = jump(u, c, n)
                if mixed(v, n):
                    assert predecessor(u, c, n)
                    root = True
                new.add(v)
                edges += 1
        layer = new
    return root, guard, edges


def local_oracle(n, states, oracle):
    """Match the same sign word at every prime power, checking all 256 words."""
    powers = [int(p)**e for p, e in fmpz(n).factor()]
    if len(powers) == 1:
        assert all(not oracle[n, w][0] for w in states)
        return

    @cache
    def masks(q, w, depth):
        if depth == 0:
            return int(w == 1), int(w == q-1)
        left = masks(q, (w*(w+1)-1) % q, depth-1)
        right = masks(q, (1+w*(1-w)) % q, depth-1)
        offset = 1 << (depth-1)
        return left[0] | (right[0] << offset), left[1] | (right[1] << offset)

    for w in states:
        all_roots = (1 << 256)-1
        plus = minus = 0
        for q in powers:
            pos, neg = masks(q, w % q, 8)
            all_roots &= pos | neg
            plus |= pos
            minus |= neg
        assert bool(all_roots & plus & minus) == oracle[n, w][0]
    masks.cache_clear()


def smooth(w, n):
    # One exponent lcm(1,...,16), checking at prime-power boundaries.
    for e in (16, 9, 5, 7, 11, 13):
        w = pow(w, e, n)
        if proper(w-1, n):
            return True
    return False


def rho(w, n):
    anchor = w
    for i in range(1, 33):
        w = (w*w+1) % n
        if proper(w-anchor, n):
            return True
        if i & (i-1) == 0:
            anchor = w
    return False


def experiment():
    cases = []
    for s, exponents in GRID:
        for m in exponents:
            n = 1+(29*s*s << m)
            radius = ((isqrt(n-1)-1)//5-1)//4
            cases.append((n, band(n, radius)))
    print("Total cold states", sum(len(states) for n, states in cases))
    starts = {(n, w) for n, states in cases for w, d in states.items() if factor(n, w, d)}
    before = process_time()
    walk = {(n, w): fixed(w, n, states) for n, states in cases for w in states}
    after = process_time()
    oracle = {(n, w): adaptive(w, n) for n, states in cases for w in states}
    done = process_time()
    ordinary = {(n, w) for n, states in cases for w in states if smooth(w, n)}
    collision = {(n, w) for n, states in cases for w in states if rho(w, n)}
    baseline = starts | ordinary | collision
    for n, states in cases:
        local_oracle(n, states, oracle)
    print("Initial square, smooth order, rho, union", len(starts), len(ordinary), len(collision), len(baseline))
    for name, results, width in (("fixed", walk, 3), ("oracle", oracle, 2)):
        selected = [{key for key, row in results.items() if row[j]} for j in range(width)]
        assert selected[0] <= selected[-1]
        for key in selected[-1]:
            assert not fmpz(key[0]).is_prime()
        print(name, "hits, beyond initial square, beyond union",
              [(len(s), len(s-starts), len(s-baseline)) for s in selected])
    print("Adaptive edges and CPU fixed/adaptive", sum(row[-1] for row in oracle.values()),
          round(after-before, 5), round(done-after, 5))
    assert prod((16, 9, 5, 7, 11, 13)) == 720720
    print("Smooth binary modular products", sum(e.bit_length()+e.bit_count()-2 for e in (16, 9, 5, 7, 11, 13)))


def check_fibers():
    count = singular = regular = 0
    for p, e in ((5, 1), (5, 3), (7, 2), (11, 2)):
        q = p**e
        for a in range(1, 4):
            for b in range(-2, 3):
                for c in range(-2, 3):
                    for d, f in ((0, 1), (1, 0), (1, 2)):
                        # P=a*x²+b*x+c, Q=d*x²+x+f.
                        u, v, z = a-b*d, a*f-c*d, b*f-c
                        resultant = v*v-u*z
                        if resultant % p == 0:
                            continue
                        fibers = [0]*q
                        critical = 0
                        for x in range(q):
                            den = d*x*x+x+f
                            h = u*x*x+2*v*x+z
                            if h % q == 0:
                                critical += 1
                            if den % p == 0 or h % p == 0:
                                continue
                            value = (a*x*x+b*x+c)*pow(den, -1, q) % q
                            fibers[value] += 1
                        assert max(fibers) <= 2 and critical <= 2
                        singular += critical
                        regular += sum(fibers)
                        count += 1
    print("Local maps, regular inputs, full critical zeros", count, regular, singular)


def bounds():
    m, j = 332_192_807, 83_048_191
    omega = (m+63)//24
    assert 4*j < 1 << 29 and omega+1 < 1 << 24
    assert comb(j+6542, 6542).bit_length() == 98_611
    cold = 2*(j-29)-2
    assert cold == 166_096_322
    budget = 26_935_000*m//2_300_000
    print("Cold lower exponent, product budget, equal share, labels beyond 4096",
          cold, budget, budget//13_894_426, budget//4097)
    for steps, distinct in [(3, omega), (10, omega), (279, 240_000), (4096, 16_384)]:
        cost = (steps+1)*distinct + 128*steps + (2*steps+1).bit_length()
        print("Steps, distinct cap, bits against square, against cold component",
              steps, distinct, cold-cost-j-omega, cold-cost-98_611)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    check_fibers()
    experiment()
    print("CPU seconds", round(process_time()-start, 5))
