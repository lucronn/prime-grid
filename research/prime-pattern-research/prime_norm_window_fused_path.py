"""Exact low-block carries and finite transposed source supports over F2."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply
from prime_norm_window_boundary_pairs import unit_power
from prime_norm_window_dissections import (
    divide_series, evaluate, polynomial, section, theta,
)
from prime_norm_window_high_sections import inputs


def submasks(n):
    current = n
    while True:
        yield current
        if not current:
            return
        current = (current-1) & n


def low_transform(values, state, stats):
    if len(values) == 1:
        return values
    half = len(values)//2
    output = [0]*len(values)
    for digit in (0, 1):
        new_state, odd = divmod(state-3*digit, 2)
        row = values[digit::2]
        if odd:
            for k in range(half):
                old = 2*k+digit-1
                row[k] ^= values[old] if old >= 0 else values[-1] << 1
            stats["additions"] += half
        output[digit::2] = low_transform(row, new_state, stats)
    return output


def block_checks(stats):
    rng = Random(3493)
    pascal = [1]
    for _ in range(1, 512):
        pascal.append(pascal[-1] ^ (pascal[-1] << 1))
    for step in (2, 4, 8, 16, 32, 64):
        width = 6*step
        mask = (1 << width)-1
        x = 30  # R(1+R)^3
        powers = [1]
        for _ in range(1, width):
            powers.append(multiply(powers[-1], x) & mask)
        source = rng.getrandbits(width)
        rows = [section(source, step, e) for e in range(step)]
        for v in range(step):
            before = stats["additions"]
            values = low_transform(rows, v-1, stats)
            assert stats["additions"]-before == step//2*(step.bit_length()-1)
            full = 0
            for a in range(step):
                quotient, rho = divmod(v-3*a-1, step)
                direct = unwrapped = 0
                for b in submasks(rho):
                    unwrapped ^= rows[a-b]
                    direct ^= rows[a-b] << int(b > a)
                    stats["direct taps"] += 1
                assert values[a] == direct
                stats["wrong carry"] += direct != unwrapped
                factor = unit_power(3, 1+quotient, 1, 6)
                reduced = multiply(factor, direct) & 63
                # Compare the block with six independent inverse-binomial coefficients.
                for k in range(6):
                    n = a+step*k
                    power = pascal[(v-3*n-1) % 512]
                    product = multiply(source, power)
                    bit = product >> n & 1
                    full |= bit << n
                    wrong = (product ^ (product << 1)) >> n & 1
                    stats["wrong Jacobian"] += bit != wrong
                    stats["inverse bits"] += 1
                assert evaluate(section(full, step, a), powers) & 63 == reduced
            assert evaluate(full, powers) == multiply(source, unit_power(3, v, 1, width)) & mask


def interval_reader(g, powers, width, stats):
    prefix = divide_series(g, 3, width)
    tri = theta(1, width)
    out = g & 1
    for low in (1, 2, 4, 8, 16, 32, 64):
        step = 8*low
        for r in (1, 3, 5, 7):
            if low*r >= width:
                continue
            cap = 1+(width-1-low*r)//step
            row = broken = 0
            for h in submasks((-3*r) % 8-1):
                k = ((r-h) % 8)*low
                value = section(prefix, step, k) ^ section(prefix, step, k-low)
                row ^= value << int(h > r)
                broken ^= value >> int(h > r)
                stats["intervals"] += 1
            kernel = multiply(unit_power(tri, r, 1, cap),
                              unit_power(1 ^ powers[1], -(3*r//8), 1, cap))
            value = multiply(kernel, evaluate(row, powers)) & ((1 << cap)-1)
            wrong = multiply(kernel, evaluate(broken, powers)) & ((1 << cap)-1)
            stats["wrong shift"] += (value ^ wrong).bit_count()
            for k in range(cap):
                out |= (value >> k & 1) << (step*k+r*low)
                stats["interval outputs"] += 1
    return out


def columns(r, unit, width):
    mask = (1 << width)-1
    current = unit & mask
    values = []
    for _ in range(width):
        values.append(current)
        current = multiply(current, r) & mask
    return values


def transpose(requests, values):
    return sum(((requests & col).bit_count() % 2) << k for k, col in enumerate(values))


def signed_checks(stats):
    powers, z, zu, f = inputs(4096)
    n = 1024
    h = section(zu, 4, 2)
    expected = section(f, 4, 2)
    common = multiply(unit_power(theta(1, n), 40, 9, n), unit_power(1 ^ powers[1], -2, 3, n))
    high = columns(powers[1], common, n)
    assert evaluate(h, high) == expected
    stats["missing unit"] += ((evaluate(h, powers) ^ expected) & ((1 << n)-1)).bit_count()
    g = {}
    for d in (0, 2, 4, 6):
        y = section(multiply(h, unit_power(3, d+1, 1, 8)), 8, d)
        factor = multiply(unit_power(z, 9*d+5, 1, 128),
                          unit_power(3, 2-3*(d//2), 3, 128))
        g[d] = multiply(y, factor) & ((1 << 128)-1)
        actual = interval_reader(g[d], powers, 128, stats)
        assert actual == section(expected, 8, d)
        stats["signed"] += 128
    rng = Random(81104)
    for start in (0, 12, 30, 56):
        panel = [(start+6*j+192*d, 1+2*(4*j+d)) for j in range(16) for d in range(4)]
        for trial in range(9):
            pairs = panel if not trial else rng.choices(panel, k=59)
            if trial == 8:
                pairs += pairs
            for bit in range(7):
                counts = Counter(i for i, tag in pairs if tag >> bit & 1)
                requests = polynomial((i for i, count in counts.items() if count % 2), n)
                answer = (requests & expected).bit_count() % 2
                taps = transpose(requests, high)
                assert (taps & h).bit_count() % 2 == answer
                assert ((taps ^ (taps >> 1)) & divide_series(h, 3, n)).bit_count() % 2 == answer
                stats["H"] += taps.bit_count()
                stats["H prefix"] += (taps ^ (taps >> 1)).bit_count()
                recovered = 0
                for d in (0, 2, 4, 6):
                    row = transpose(section(requests, 8, d), powers[:128])
                    stats["G"] += row.bit_count()
                    stats["G prefix"] += (row ^ (row >> 1)).bit_count()
                    recovered ^= (row & g[d]).bit_count() % 2
                assert recovered == answer
                stats["mask bits"] += 1
                stats["empty"] += not requests
                stats["deduplication"] += sum(expected >> i & 1 for i in counts) % 2 != answer


def live(target, e, kind, prefix):
    if kind == "H":
        step = 8
        v = 2+prefix
    else:
        step = 8*(target & -target)
        v = prefix
    rho = (v-3*target-1) % step
    delta = (target-e) % step
    return (rho & delta) == delta


def support_checks(stats):
    width = 4096
    r = polynomial((d*j*j for d in (1, 2, 3, 6)
                    for j in range(1, isqrt(width)+1)), width)
    common = multiply(unit_power(theta(1, width), 40, 9, width),
                      unit_power(1 ^ r, -2, 3, width))
    for kind, unit in (("G", 1), ("H", common)):
        cols = columns(r, unit, width)
        for prefix in (0, 1):
            values = cols if not prefix else [a ^ b for a, b in zip(cols, cols[1:]+[0])]
            for step in (8, 16, 32, 64):
                allowed = [n for n in range(step) if
                           (n % 2 == 0 if kind == "H" else n % (step//4) != 0)]
                largest = 0
                for a in allowed:
                    for e in range(step):
                        word = section(values[e], step, a)
                        assert bool(word) == live(a, e, kind, prefix)
                        if word:
                            hit = a+step*((word & -word).bit_length()-1)
                            largest = max(largest, hit)
                            assert hit < step**3//8
                        stats["residue tests"] += 1
                print(kind, "prefix" if prefix else "raw", step, "last first hit", largest)
                for offset in range(8):
                    targets = [base+allowed[(offset+k) % len(allowed)]
                               for k, base in enumerate((1024, 2368, 3968))]
                    req = polynomial(targets, width)
                    taps = transpose(req, values)
                    for e in range(step):
                        active = [t for t in targets if live(t, e, kind, prefix)]
                        actual = section(taps, step, e)
                        assert bool(active) == bool(actual)
                        stats["combined"] += 1
                        if active:
                            top = max(active)
                            hits = section(values[e], step, top % step)
                            first = (hits & -hits).bit_length()-1
                            index = top//step-first
                            assert index >= 0 and actual >> index & 1
                            stats["witness"] += 1
                for e in range(step):
                    for a in allowed:
                        if live(a, e, kind, prefix) and not (values[e] >> a & 1):
                            stats["early counterexamples"] += 1
                    hits = sum(values[e] >> a & 1 for a in allowed)
                    stats["gap counterexamples"] += hits*(hits-1)//2


if __name__ == "__main__":
    stats = Counter()
    block_checks(stats)
    signed_checks(stats)
    support_checks(stats)
    print(dict(stats))
    assert all(stats[k] for k in ("wrong carry", "wrong Jacobian", "wrong shift",
                                  "missing unit", "deduplication", "gap counterexamples"))
