"""Sparse triangular children and finite witnesses after masked substitution."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply
from prime_norm_window_boundary_pairs import unit_power
from prime_norm_window_dissections import dilate, evaluate, polynomial, section, theta
from prime_norm_window_high_sections import inputs


def inverse_coefficient(poly, n, jacobian=True):
    # Select the Lucas submasks of the low bits of the binomial exponent.
    exponent = (-3*n-int(jacobian)) & ((1 << n.bit_length())-1)
    sub = exponent
    bit = 0
    while True:
        if sub <= n:
            bit ^= poly >> (n-sub) & 1
        if sub == 0:
            return bit
        sub = (sub-1) & exponent


def source_lanes(stats):
    width = 4096
    powers, z, zu, f = inputs(width)
    h = section(zu, 4, 2)
    n = width//32
    mask = (1 << n)-1
    x = polynomial((j*j for j in range(1, isqrt(n)+1, 2)), n)
    x_powers = [1]
    for _ in range(1, n):
        x_powers.append(multiply(x_powers[-1], x) & mask)
    r = powers[1] & mask
    assert multiply(r, unit_power(1 ^ r, 3, 1, n)) & mask == x
    sources = {}
    for d in (0, 2, 4, 6):
        y = section(multiply(h, unit_power(3, d+1, 1, 8)), 8, d)
        factor = multiply(unit_power(z, 9*d+5, 1, n),
                          unit_power(3, 2-3*(d//2), 3, n))
        g = multiply(y, factor) & mask
        c = sum(inverse_coefficient(g, j) << j for j in range(n))
        expected = section(f, 32, 2+4*d)
        assert evaluate(c, x_powers) == expected == evaluate(g, powers) & mask
        sources[d] = c
        for j in range(n):
            stats["wrong Jacobian"] += inverse_coefficient(g, j, False) != (c >> j & 1)
    return sources, x_powers, section(f, 4, 2)


def make_paths(sources, x_powers, expected, stats):
    paths = {}
    values = {}
    cuts = {}
    width = len(x_powers)
    mask = (1 << width)-1
    tri = theta(1, width)
    for i in range(0, 8*width, 2):
        j, d = divmod(i, 8)
        answer = expected >> i & 1
        if not j:
            key = (d, 0, 0, 0, 0)
            values[key] = sources[d] & 1
            paths[i] = {key}
            assert values[key] == answer
            stats["zero"] += 1
            continue
        low = j & -j
        w, r = divmod(j//low, 8)
        branch = section(sources[d], 8*low, r*low)
        direct = multiply(unit_power(tri, r, 1, width), evaluate(branch, x_powers))
        assert direct >> w & 1 == answer
        retained = set()
        for a in (0, 1):
            label = d, low, r, a
            if label not in cuts:
                coeff = unit_power(tri, (r-1)//2+4*a, 1, width)
                cuts[label] = multiply(coeff, evaluate(section(branch, 2, a), x_powers)) & mask
        wrong = 0
        for n in range(isqrt(2*w)+1):
            t = n*(n+1)//2
            if t > w:
                break
            u, a = divmod(w-t, 2)
            label = d, low, r, a
            key = (*label, u)
            assert key not in retained
            retained.add(key)
            values[key] = cuts[label] >> u & 1
            wrong ^= cuts[d, low, r, a ^ 1] >> u & 1
        assert sum(values[key] for key in retained) % 2 == answer
        paths[i] = retained
        stats["folded"] += 1
        stats["individual taps"] += len(retained)
        stats["wrong parity"] += wrong != answer
        stats["missing child"] += sum(values[key] for key in retained if key[3]) % 2
    return paths, values


def masks(paths, values, expected, stats):
    rng = Random(81104)
    for start in (0, 12, 30, 56):
        panel = [(start+6*j+192*d, 1+2*(4*j+d)) for j in range(16) for d in range(4)]
        for trial in range(9):
            pairs = panel if not trial else rng.choices(panel, k=59)
            if trial == 8:
                pairs += pairs
            for bit in range(7):
                counts = Counter(i for i, tag in pairs if tag >> bit & 1)
                live = {i for i, count in counts.items() if count % 2}
                taps = Counter(key for i in live for key in paths[i])
                keep = {key for key, count in taps.items() if count % 2}
                actual = sum(values[key] for key in keep) % 2
                assert actual == sum(expected >> i & 1 for i in live) % 2
                stats["mask bits"] += 1
                stats["empty"] += not live
                stats["requests"] += sum(counts.values())
                stats["retained"] += len(live)
                stats["raw taps"] += sum(taps.values())
                stats["live taps"] += len(keep)
                stats["no cancellation"] += actual != sum(values[key] for key in taps) % 2


def finite_witnesses(stats):
    width = 16_384
    tri = theta(1, width)
    square = dilate(tri, 2, width)
    mask = (1 << width)-1
    f = tri
    powers = {}
    for e in range(1, 256, 2):
        powers[e] = f
        f = multiply(f, square) & mask
    for step in (2, 4, 8, 16, 32, 64, 128):
        first = {}
        limit = 8*step if step <= 32 else step
        for e in range(1, limit, 2):
            reduced = e % step
            pole = sum(k*((4*(step//k)**2-1)//3)
                       for k in (1 << i for i in range(step.bit_length()-1)) if reduced & k)
            assert 3*pole < 8*step**2
            need = set(range(step))
            bits = powers[e]
            while need and bits:
                term = bits & -bits
                bits ^= term
                index = term.bit_length()-1
                residue = index % step
                if residue in need:
                    first[e, residue] = index
                    need.remove(residue)
                    assert 8*index+reduced <= step*pole
                    stats["first hits" if step <= 32 else "extra first hits"] += 1
            assert not need
        high = (step-1)*(2*step-1)//3
        inverse = pow(3, -1, step)
        assert max(first.values()) == first[inverse, inverse] == high
        assert ((4*step-3)**2-1)//24 == high
        print("step, largest first hit, Euler residue", step, high, inverse)
        if step > 32:
            continue
        for r in (1, 3, 5, 7):
            for a in range(step):
                top = 4095-r
                e = r+8*a
                hit = a+first[e, (top-a) % step]
                assert hit < top-64
                k = (top-hit)//step
                source = a+step*k
                # Inject one source monomial and recompute the entire masked response.
                coeff = unit_power(tri, r+8*source, 1, hit-a+1)
                response = coeff << source
                assert sum(response >> j & 1 for j in (top, 64, 23)) % 2 == 1
                stats["witnesses"] += 1
            for w in range(1, step):
                for other in range(w):
                    for a in range(other+1):
                        # No further coefficient in residue a fits below these two inputs.
                        candidate = powers[r+8*a] << a
                        if candidate >> w & candidate >> other & 1:
                            stats["gap counterexamples"] += 1


if __name__ == "__main__":
    stats = Counter()
    sources, x_powers, expected = source_lanes(stats)
    masks(*make_paths(sources, x_powers, expected, stats), expected, stats)
    finite_witnesses(stats)
    print(dict(stats))
    assert all(stats[k] for k in ("wrong Jacobian", "wrong parity", "missing child",
                                  "empty", "no cancellation", "gap counterexamples"))
