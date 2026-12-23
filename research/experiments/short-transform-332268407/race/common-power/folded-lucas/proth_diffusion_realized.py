"""Realize the fixed-mask rank minors by legal lower digits and an odd zero-key count."""

from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundary import transpose
from proth_diffusion_compose import apply, coordinates
from proth_diffusion_lowzero import evaluate, machine


L = 166096401
DEPTH = 40000000
A = 4999995
STEPS = 23


def bounds():
    """Only small integers are needed for the actual bit-position bounds."""
    s = 4*A
    f = L-3-DEPTH
    assert (2*s+1)*8 < 1 << (DEPTH-2*s)
    assert f-2*s-3 > (L-2)//2
    assert f >= DEPTH+10
    for step in range(STEPS):
        low = ((f+4) >> step)-4
        assert 6*(1 << step)+L+2 < (2*low) << step
    low = ((f+4) >> STEPS)-4
    high = ((L+5) >> STEPS)-4
    assert (low, high) == (11, 15)
    assert 6*(1 << STEPS)+L+2 < 26 << STEPS
    assert STEPS*(1 << 10) < 1 << 15 and 6+(L+2)//2+15 < L-3
    print("Split, log2 separated and ordered rank bounds", DEPTH+3, s, A-3)


def choose(carry, r):
    if r <= 1 or (carry == 0 and r == 3):
        return 4*carry+r, 0
    return 4*carry+1, r-1


def check_carry():
    """A carry of one requires odd weight, two requires weight three mod four."""
    for carry, mask in enumerate((0, 1, 3)):
        for weight in range(4):
            if weight & mask != mask:
                continue
            for r in range(4):
                d, following = choose(carry, r)
                child = 2*weight+d
                assert d+following == 4*carry+r
                assert not d & ~(2*child+1)
                needed = (0, 1, 3)[following]
                assert child & needed == needed


def correction(value):
    """Represent cost value/16 with bounded digits. Return the new binary weight."""
    exponent = (value & -value).bit_length()-1
    assert exponent >= 6
    base = exponent//2-2
    word = value >> (2*base+4)
    carry = 0
    digits = {}
    for j in reversed(range((word.bit_length()+1)//2)):
        d, carry = choose(carry, (word >> (2*j)) & 3)
        if d:
            digits[base+j] = d
    if carry:
        digits[base-1] = 4*carry
    weight = sum(d << j for j, d in digits.items())
    assert weight & -weight == 1 << base
    assert weight**2 < 64*value
    assert 16*sum(d << (2*j) for j, d in digits.items()) == value
    return digits, weight


def ordinary(y, d):
    """Return one legal path for a small prescribed weight and cost."""
    if not y:
        return () if not d else None
    for digit in range(y % 2, min(d, y)+1, 2):
        if digit & ~(2*y+1) or (d-digit) % 4:
            continue
        top = ordinary((y-digit)//2, (d-digit)//4)
        if top is not None:
            return (digit,)+top
    return None


def build_endings(data):
    """Find one small legal tail for every possible correction endpoint."""
    forward, initial, goal = data
    reverse = tuple(map(transpose, forward))

    @cache
    def backwards(x, d):
        if not x and not d:
            return goal
        return apply(backwards(x//2, d//2), reverse[2*(x % 2)+d % 2])

    @cache
    def small(y, d):
        digits = ordinary(y, d)
        assert digits is not None
        return digits

    def larger(q, n):
        # A new digit above a short suffix. Both choices are legal for every q.
        for j in range(1, n-1):
            for top in (1, (1 << (n-j+1))-1):
                for y, d in ((1, 1), (3, 5), (5, 17), (7, 9), (7, 21), (9, 65)):
                    if y >= 1 << j:
                        continue
                    x = (q << n)+(top << j)+y
                    delta = (top << (2*j))+d
                    if (initial & backwards(x, delta)).bit_count() % 2:
                        tail = small(y, d)
                        return tail+(0,)*(j-len(tail))+(top,)
        raise AssertionError((q, n))

    endpoints = {}
    for n in range(11, 16):
        row = radix_rows((1 << n)-1)
        tests, basis, pivots = [], [], {}
        for y in range(1, 48, 2):
            for d in monomials(row(y)):
                state = initial
                for j in range(n):
                    state = apply(state, forward[2*((y >> j) & 1)+((d >> j) & 1)])
                coordinates(state, basis, pivots)
                if len(basis) > len(tests):
                    tests.append((state, small(y, d)))
        count = extra = 0
        for q in range(1, 1 << (26-n), 2):
            col = backwards(q, 0)
            for state, path in tests:
                if (state & col).bit_count() % 2:
                    break
            else:
                path = larger(q, n)
                extra += 1
            endpoints[q << n] = path
            count += 1
        print("Endpoint exponent, cases, extended tails", n, count, extra)
    assert len(endpoints) == 31744
    return endpoints


def realize(f, depth, s, steps, x, v, endpoints):
    """Construct one complete lower path at a test scale."""
    h = 1 << depth
    width = 1 << s
    u = 28*h-3*width+x
    ell = width**2-v
    assert v.bit_count() <= s
    digits = {}
    running = u
    for j, e in enumerate(reversed(list(monomials(ell))), 3):
        assert running >> (j+e-1) & 1
        digits[f-j] = 1 << (2*j+e)
        running += 1 << (j+e)
    assert 27*h < running < 29*h
    value = running << f
    for _ in range(steps):
        block, value = correction(value)
        assert max(block) < min(digits)
        digits.update(block)
    tail = endpoints[value]
    assert len(tail) <= min(digits)
    digits.update(enumerate(tail))
    return u, ell, digits


def controls(data, endpoints):
    """Check each full digit and the unshortened zero-key response on small inputs."""
    length, depth, s, steps = 2368, 64, 2, 7
    f = length-depth-3
    count = 0
    for x in range(1 << s):
        for v in range(1 << (2*s)):
            if v.bit_count() > s:
                continue
            u, ell, digits = realize(f, depth, s, steps, x, v, endpoints)
            weight = u
            for j in reversed(range(f)):
                d = digits.get(j, 0)
                weight = 2*weight+d
                assert not d & ~(2*weight+1)
            cost = sum(d << (2*j) for j, d in digits.items())
            delta = cost-(ell << (2*f))
            assert 0 <= 16*delta < weight < 30 << (depth+f)
            assert 12*weight <= 1 << (2*f-1)
            assert evaluate(data, weight, delta) == 1
            count += 1
    print("Complete lower paths and unshortened zero-key evaluations", count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    check_carry()
    data = machine(True)
    controls(data, build_endings(data))
    print("CPU seconds", round(process_time()-start, 4))
