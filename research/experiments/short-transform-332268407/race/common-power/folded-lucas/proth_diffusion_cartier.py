"""A binary Cartier transfer with reflection at each doubling of the theta level."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_slope import direct, known_point
from proth_diffusion_walk import EXPONENT


def multiply(a, b, precision):
    if a.bit_count() > b.bit_count():
        a, b = b, a
    result = 0
    while a:
        low = a & -a
        result ^= b << (low.bit_length()-1)
        a ^= low
    return result & ((1 << precision)-1)


def monomials(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def merged_basis(precision):
    """H_r in t coordinates. Compute each Artin-Schreier root of constant zero."""
    terms = [1]
    roots = []
    while len(terms) < precision:
        alpha = multiply(terms[-1], terms[-1], precision) << 1
        h = 0
        while alpha:
            h ^= alpha
            alpha = multiply(alpha, alpha, precision)
        roots.append(h)
        size = len(terms)
        for r in range(size, 2*size):
            value = 1
            for i in monomials(r):
                value = multiply(value, roots[i] ^ ((r >> (i+1)) & 1), precision)
            terms.append(value)
    return terms


def update(states, k, tail, wrap=True):
    """Expand all branches of level k that can reach the requested tail."""
    size = 1 << k
    out = set()
    if wrap and k % 2 == 0 and size//2 <= tail:
        out.add((1, size-1))
    for w, r in states:
        row = (w+r)//2
        eps = (row-r) % 2
        b = r
        while True:
            column = r-2*b-eps
            if column < 0 and wrap and size//2 <= tail:
                column += size
            if column >= 0 and row+column <= 2*tail:
                key = row, column
                if key in out:
                    out.remove(key)
                else:
                    out.add(key)
            if b == 0:
                break
            b = (b-1) & r
    return out


def evaluate(states, k, height, basis):
    """Substitute t=Delta(q) after the final selection."""
    terms = 0
    for w, r in states:
        exponent = (w-r)//2
        terms ^= basis[r] << exponent if exponent >= 0 else basis[r] >> -exponent
    precision = height+1
    delta = sum(1 << (i*i) for i in range(1, isqrt(height)+1, 2))
    result = 0
    for i in range(height, -1, -1):
        result = multiply(result, delta, precision) ^ ((terms >> i) & 1)
    power = 1 if k % 2 else 2
    return result ^ sum(1 << (power*i*i) for i in range(1, isqrt(height//power)+1))


def denominator(k, height):
    step = 2 << k
    bits = 1
    i = 1
    while step*i*i-i <= height:
        for j in (step*i*i-i, step*i*i+i):
            if j <= height:
                bits ^= 1 << j
        i += 1
    return bits


def reference(k, height):
    return sum((len(direct(1+(h << (k+3)))) % 2) << h for h in range(height+1))


def compare():
    height = 255
    basis = merged_basis(2*height+2)
    checks = 0
    for k in range(1, 9):
        size = 1 << k
        for s in range(size//2):
            product = multiply(basis[size-1], basis[s], 2*height+2)
            assert product == (basis[size-1-s] << s) % (1 << (2*height+2))
            checks += 1
    print("Reflection identities checked", checks)
    raw = []
    for target in range(11):
        start = process_time()
        states = set()
        peak = 0
        for k in range(1, target+1):
            states = update(states, k, height << (target-k))
            peak = max(peak, len(states))
        normalized = evaluate(states, target, height, basis)
        got = multiply(normalized, denominator(target, height), height+1)
        elapsed = process_time()-start
        direct_start = process_time()
        expected = reference(target, height)
        direct_time = process_time()-direct_start
        assert got == expected, (target, list(monomials(got ^ expected))[:10])
        raw.append(got)
        if target in (2, 4, 6, 8, 9, 10):
            print("Depth, peak states, final states, raw ones, transfer/direct CPU",
                  target, peak, len(states), got.bit_count(), round(elapsed, 5),
                  round(direct_time, 5))
    print("Raw coefficients matched", len(raw)*(height+1))
    return raw


def cutoff(depth, height):
    """Last level whose reflection can affect coefficients 0 through height."""
    return min(depth, (depth+height.bit_length())//2)


def jump_checks(raw):
    limit = 255
    basis = merged_basis(2*limit+2)
    comparisons = 0
    losses = []
    for target in range(4, 11):
        for height in (1, 2, 5, 13, 29, 53, 91):
            last = cutoff(target, height)
            states = set()
            for k in range(1, last+1):
                states = update(states, k, height << (target-k))
            earlier = states
            for k in range(last+1, target+1):
                states = update(states, k, height << (target-k), wrap=False)
            result = evaluate(states, target, height, basis)
            result = multiply(result, denominator(target, height), height+1)
            expected = raw[target] % (1 << (height+1))
            assert result == expected
            comparisons += 1
            # Negative control. Truncate the intermediate series prematurely.
            if last < target:
                valid = {(w, r) for w, r in earlier if w+r <= 2*height}
                early = evaluate(valid, last, height, basis)
                failed = sum(1 << (u >> (target-last)) for u in monomials(early)
                             if u % (1 << (target-last)) == 0)
                failed = multiply(failed, denominator(target, height), height+1)
                if failed != expected:
                    losses.append((target, height, (expected ^ failed).bit_count()))
    print("Jump checks, fixed-width failures, first examples", comparisons, len(losses), losses[:3])


def target_checks():
    assert known_point(93, 29) == (525975762176665, 102720916647412)
    depth = 93-3
    last = cutoff(depth, 29)
    assert depth-last == 43 and 29 << (depth-last) > 1 << 28
    assert last > 28
    print("Prime control: last level, further sections, required index",
          last, depth-last, 29 << (depth-last))
    depth = EXPONENT-3
    for height in (29, 2+3*((1 << 26)-1)):
        last = cutoff(depth, height)
        skip = depth-last
        assert 2*last <= depth+height.bit_length() < 2*(last+1)
        assert skip+height.bit_length() <= last+1
        print("Target height, last level, bare sections, required index bits",
              height, last, skip, height.bit_length()+skip)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    jump_checks(compare())
    target_checks()
    print("CPU seconds", round(process_time()-start_time, 4))
