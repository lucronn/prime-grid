"""One extra projection checks and repairs the post-quarter integer wraps."""

from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from random import Random

from gfn_discovery_quarter_mask import (
    N, branch_factor, first, multiply, norm_adjoint, project, raw_square, second,
)


CASES = ((1092616193, 239571712, 2048), (1102053377, 884896390, 1024),
         (1091043329, 861542253, 1024))


def root(q, rho, w):
    assert (q-1) % (2*w) == 0
    omega = pow(3, (q-1)//(2*w), q)
    assert pow(omega, w, q) == q-1
    t = next(pow(omega, j, q) for j in (1, 3, 5, 7)
             if pow(omega, j*7*w//4, q) == rho)
    assert all(pow(t, j*w//4, q) != rho for j in (1, 3, 5))
    return t


def codebook(q, t, w):
    powers = [1]
    for _ in range(2*w-1):
        powers.append(powers[-1]*t % q)
    logs = {value: i for i, value in enumerate(powers)}
    assert len(logs) == 2*w
    keys = {1: ((0,), 1)}
    for j in range(w):
        value = (1+powers[j]) % q
        key = pow(value, 2*w, q)
        if key in keys:
            old, inverse = keys[key]
            rotation = logs[value*inverse % q]
            return None, (old[1], j, rotation)
        keys[key] = ((0, j), pow(value, -1, q))
    return (powers, logs, keys), None


def vector(indices, w):
    terms = Counter()
    for i in indices:
        terms[i % w] += -1 if i//w % 2 else 1
    return {i: x for i, x in terms.items() if x}


def decode(s, q, book):
    if s == 0:
        return {}
    powers, logs, keys = book
    entry = keys.get(pow(s, len(powers), q))
    if entry is None:
        return None
    offsets, inverse = entry
    i = logs[s*inverse % q]
    return vector((i+j for j in offsets), len(powers)//2)


def checked(s, upper, q, book, radius=2):
    candidate = decode(s, q, book)
    if candidate is None:
        return None
    weight = sum(map(abs, candidate.values()))
    if weight > upper or weight + upper > 2*radius:
        return None
    return candidate


def triples(q, rho):
    """Add one representative per translation orbit and check the first collision."""
    for w in (8, 16, 32, 64, 128, 256):
        book, _ = codebook(q, root(q, rho, w), w)
        powers, logs, keys = book
        for a, b in combinations_with_replacement(range(2*w), 2):
            if w in (a, b, b-a):
                continue
            pattern = (0, a, b)
            rotations = [tuple(sorted((u-r) % (2*w) for u in pattern)) for r in pattern]
            if pattern != min(rotations):
                continue
            value = (1+powers[a]+powers[b]) % q
            key = pow(value, 2*w, q)
            if key in keys:
                old, inv = keys[key]
                rotation = logs[value*inv % q]
                assert vector(pattern, w) != decode(value, q, book)
                assert sum(powers[(i+rotation) % (2*w)] for i in old) % q == value
                print("Best triple width, keys, next collision", w//2, count, old, rotation, pattern)
                return w//2
            keys[key] = (pattern, pow(value, -1, q))
            s = value * powers[b] % q
            assert checked(s, 3, q, book, 3) == vector((i+b for i in pattern), w)
        count = len(keys)
        assert count == 1+w+(2*w*w+1)//3
    raise AssertionError("Expected an overfull triple table")


def moments(indices, powers, q):
    """Recover a cubic with the signed error nodes as roots, padding with zeros."""
    s, p3, p5 = [sum(powers[i*j % len(powers)] for i in indices) % q for j in (1, 3, 5)]
    h = (p3 - s**3)*pow(3, -1, q) % q
    if h:
        pair = (s*s - (p5 - s**5)*pow(5*h, -1, q)) % q
        triple = (h + s*pair) % q
    else:
        pair = triple = 0
    a, b, c = [powers[i] for i in indices] + [0]*(3-len(indices))
    assert s == (a+b+c) % q and pair == (a*b+a*c+b*c) % q and triple == a*b*c % q


def small(q, rho):
    w = 8
    t = root(q, rho, w)
    book, _ = codebook(q, t, w)
    powers = book[0]
    checks = Counter()
    for size in range(7):
        for indices in combinations_with_replacement(range(2*w), size):
            target = vector(indices, w)
            if sum(map(abs, target.values())) != size:
                continue
            s = sum(powers[i] for i in indices) % q
            if size <= 2:
                assert checked(s, size, q, book) == target
            if size <= 3:
                moments(indices, powers, q)
            if 1 <= size <= 4:
                assert s
            if size:
                assert any(sum(powers[i*j % (2*w)] for i in indices) % q for j in (1, 3, 5))
            checks[size] += 1
    return list(checks.values())


def physical(q, rho, width):
    depth = ((q-1) & -(q-1)).bit_length()-1
    assert (1 << depth) * ((q-1) >> depth) == q-1
    for w in (1 << i for i in range(3, 22)):
        extension = max(1, (2*w) >> depth)
        assert pow(q, extension, 2*w) == 1
        if extension > 1:
            assert pow(q, extension//2, 2*w) != 1
            assert extension*(N//w) == N//(1 << (depth-1))
        elif w <= 2*width:
            t = root(q, rho, w)
            trial, collision = codebook(q, t, w)
            assert (collision is None) == (w <= width)
            if w == width:
                book = trial
            if collision:
                old, j, rotation = collision
                left = vector((0, j), w)
                right = vector((rotation, rotation+old), w)
                assert old >= 0 and left != right
                assert (1+pow(t, j, q)-pow(t, rotation, q)*(1+pow(t, old, q))) % q == 0
                print("First failed width and collision", w, collision)
    w = width
    powers, logs, keys = book
    assert len(keys) == w+1 and len(logs) == 2*w
    for j in range(w):
        i = (37*j + w - 1) % (2*w)
        total = (powers[i] + powers[(i+j) % (2*w)]) % q
        assert checked(total, 2, q, book) == vector((i, i+j), w)
        assert checked(total, 3, q, book) is None
    for i, s in enumerate(powers):
        assert checked(s, 3, q, book) == vector((i,), w)
    assert checked(0, 4, q, book) == {} and checked(0, 5, q, book) is None
    # A nonzero five-term block vanishes, so an unqualified zero test is unsafe.
    for i in range(1, 32):
        for j in range(i+1, w):
            s = (1+powers[i]+powers[j]) % q
            wrong = decode(s, q, book)
            if wrong is None or sum(map(abs, wrong.values())) != 2:
                continue
            difference = Counter(vector((0, i, j), w))
            difference.subtract(wrong)
            assert sum(map(abs, difference.values())) == 5
            assert sum(a*powers[k] for k, a in difference.items()) % q == 0
            assert checked(s, 3, q, book) is None
            print("Prime, root depth, width, t, undetected weight five",
                  q, depth, w, powers[1], dict(difference))
            return book
    raise AssertionError("No negative control found")


def centered(x, q):
    return (x + q//2) % q - q//2


def shifted(data, n, root_value):
    return {(i+1) % n: a * (root_value if i == n-1 else 1) for i, a in data.items()}


def syndrome(cube, remainder, partial, predicted, base, s, u, q, n, w, t):
    """Return the projected residual divided by 2SU with both signed shifts."""
    length = n//w
    c, r, b, a = [project(x, length, t, q) for x in (cube, remainder, partial, predicted)]
    jc = shifted(c, length, t)
    jr = shifted(r, length, t)
    inv = pow(2*s*u, -1, q)
    out = {}
    for i in jc.keys() | r.keys() | jr.keys() | b.keys() | a.keys():
        value = jc.get(i, 0)+base*r.get(i, 0)-jr.get(i, 0)-s*b.get(i, 0)-s*u*a.get(i, 0)
        if value % q:
            out[i] = value*inv % q
    return out


def quartic(data, factor, n):
    length = n//4
    output = {}
    for i in {pos % length for pos in data}:
        row = tuple(data.get(i+j*length, 0) for j in range(4))
        for j, v in enumerate(multiply(factor, row)):
            if v:
                output[i+j*length] = v
    return output


def integrated(plan, q, rho, w, book, n):
    """Sparse physical integer square, followed by planted errors in the quartic wrap."""
    rng = Random(n+plan.d+q)
    s, u = plan.s, plan.t//q
    base = plan.radix
    f = branch_factor(q, rho)
    norm, g = norm_adjoint(f)
    assert norm == q and sum(map(abs, g)) < q//2
    x = {i: rng.randrange(-base+1, base) for i in [0, 1, n-1] + rng.sample(range(2, n-1), 12)}
    c = raw_square(x, n)
    r = {i: centered(v, s) for i, v in c.items()}
    b = {i: (v-r[i])//s for i, v in c.items()}
    jb = shifted(b, n, -1)
    d = {i: plan.d*r.get(i, 0)+jb.get(i, 0) for i in r.keys() | jb.keys()}
    partial = {i: centered(y, u) + rng.randint(-2, 2)*u for i, y in d.items()}
    a = {i: (v-partial[i])//u for i, v in d.items()}
    length = n//w
    errors = {0: 1, (w-1)*length: -1, 1: -2, n-1: 1}
    noise = {i: rng.choice((-1, 1)) for i in rng.sample(range(n), 17)}
    f_errors = quartic(errors, f, n)
    predicted = {i: a.get(i, 0) - 2*(noise.get(i, 0)+f_errors.get(i, 0))
                 for i in a.keys() | noise.keys() | f_errors.keys()}
    retained = syndrome(c, r, partial, predicted, base, s, u, q, n, 4, rho)
    v = {i+j*(n//4): centered(z*weight, q) for i, z in retained.items()
         for j, weight in enumerate(g)}
    assert v == quartic(noise, g, n)
    fv = quartic(v, f, n)
    assert fv == {i: q*y for i, y in noise.items()}
    interim = {i: predicted.get(i, 0)+2*(fv.get(i, 0)//q) for i in predicted.keys() | fv.keys()}
    t = book[0][1]
    for root_value, width in ((rho, 4), (t, w)):
        z = project(x, n//width, root_value, q)
        expected = raw_square(z, n//width, wrap=root_value)
        expected = {i: y % q for i, y in expected.items() if y % q}
        assert expected == project(c, n//width, root_value, q)
    residue = syndrome(c, r, partial, interim, base, s, u, q, n, w, t)
    multiplier = sum(y*pow(t, j*w//4, q) for j, y in enumerate(f))
    inverse = pow(multiplier, -1, q)
    projected = {i: inverse*z % q for i, z in residue.items()}
    assert projected == project(errors, length, t, q)
    recovered = {}
    for i, z in projected.items():
        for j, y in checked(z, 2, q, book).items():
            recovered[i+j*length] = y
    assert recovered == errors
    repair = quartic(recovered, f, n)
    for i in interim.keys() | a.keys() | repair.keys():
        assert interim.get(i, 0) + 2*repair.get(i, 0) == a.get(i, 0)
    damaged = dict(c)
    damaged[n-1] *= -1
    assert syndrome(damaged, r, partial, interim, base, s, u, q, n, w, t) != residue


def prices():
    unit = N//32
    field = 4096*(641+591+1286)
    saved = 3*field//4
    for w in (64, 128, 1024, 2048):
        radius = 3 if w < 1024 else 2
        for charge in (2, 12):
            cost = field//w + charge*unit + 128*unit//w
            reserve = saved - cost - 104*unit
            probability = (N//w)*comb(w, radius+1)*1e-5**(radius+1)
            print("w, charge, visits, remaining/word, fallback limits, illustrative union",
                  w, charge, cost, (saved-cost)/unit, reserve/saved, reserve/137338550, probability)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable syndrome checks")
    plans = (first(), second())
    for prime, retained_root, width in CASES:
        print("Small error classes", small(prime, retained_root))
        assert triples(prime, retained_root) == (128 if prime == 1102053377 else 64)
        tables = physical(prime, retained_root, width)
        for fixture in plans:
            for size in (4*width, N):
                integrated(fixture, prime, retained_root, width, tables, size)
    print("Integrated checks", len(CASES)*len(plans)*2)
    prices()
