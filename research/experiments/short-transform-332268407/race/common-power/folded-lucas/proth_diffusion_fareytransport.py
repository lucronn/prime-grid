"""Route square-height crossing events to dyadic slope blocks and sum by reciprocity."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bridge import L
from proth_diffusion_fareydual import bit, least, solutions


@cache
def prefix(n, square, stop):
    """Mask up to the floor of a non-odd endpoint, reduced modulo sixteen."""
    value = 0
    for z in range(1, stop+1, 2):
        value ^= bit(n*(z*z+square))
    return value


def route(P, g):
    """One exact radical per endpoint. Group crossings by their integer parts."""
    W = P//g
    R = W//g
    events = [0]*(W//2)
    rational = 0
    count = 0
    for b in range(1, R, 2):
        for a in range(1, (R-1)//b+1, 2):
            if gcd(a, b) != 1:
                continue
            n = a*b
            width = isqrt(W*W-g*g*n*n)
            origin = 2*W*pow(a, -1, b)
            raw = (a*origin-W+width)//n % W
            folded = min(raw, W-1-raw)
            value = prefix(n % 32, g*g % 32, folded % 16)
            events[folded] ^= value
            count += 1
            if a*(1+g*g*b*b) < 2*W:
                assert value == prefix(n % 32, g*g % 32, origin//b % 16)
                rational ^= value
    return events, rational, count


def boundary(P, g, x):
    """Evaluate the transported prefix at an arbitrary even block boundary."""
    W = P//g
    value = 0
    for n in range(1, W//g, 2):
        start = (-n*x)//W
        for s in (start, start+1):
            if (s*s-1) % n == 0 and (n*x+s*W)**2+(g*n)**2 < W*W:
                value ^= prefix(n % 32, g*g % 32, x % 16)
    return value


def parity(values):
    result = 0
    for value in values:
        result ^= value
    return result


def progression(lower, upper, b, residue, scale):
    """XOR all odd a in (lower,upper] congruent to residue modulo b."""
    if upper <= lower:
        return 0
    initial = lower+1+(residue-lower-1) % b
    if initial % 2 == 0:
        initial += b
    if initial > upper:
        return 0
    count = 1+(upper-initial)//(2*b)
    value = 0
    for index in range(count % 16):
        value ^= bit(scale*(initial+2*b*index))
    return value


def reciprocal(P, g):
    """Full valuation layer using rational thresholds and progression masks."""
    W = P//g
    R = W//g
    B = 1 << (R.bit_length()//2)
    assert R <= B*B <= 2*R
    value = 0
    probes = 0
    for b in range(1, B, 2):
        limit = min(B-1, (R-1)//b)
        for a in range(1, limit+1, 2):
            if gcd(a, b) == 1:
                stop = (2*W*pow(a, -1, b))//b
                value ^= prefix(a*b % 32, g*g % 32, stop % 16)
        for ell in range(1, 2*W//B, 2):
            probes += 1
            if gcd(ell, b) > 1:
                continue
            residue = 2*W*pow(ell, -1, b) % b
            divisor = ell*ell+g*g*b*b
            scale = divisor*pow(b, -1, 32) % 32
            threshold = (2*W*ell)//divisor
            if ell < g*b:
                value ^= progression(threshold, limit, b, residue, scale)
            value ^= progression(B, threshold, b, residue, scale)
    assert probes == W//2
    return value


def rational_prefix(h, g, b):
    """All a at this denominator with a(1+g²b²)<2W, via a reversed last period."""
    exponent = h+2-(g.bit_length()-1)
    divisor = 1+g*g*b*b
    period = 32*b
    power = pow(2, exponent, period*divisor)
    cap = power//divisor
    value = 0
    for a in range(1, min(cap, period-1-cap)+1, 2):
        if gcd(a, b) == 1:
            stop = (power*pow(a, -1, b))//b
            value ^= prefix(a*b % 32, g*g % 32, stop % 16)
    return value


def by_inverse(h, b):
    """Independent CRT evaluation for g=2 using the inverse residue up to sign."""
    divisor = 1+4*b*b
    v = pow(2, h+1, 32*b)
    remainder = pow(2, h+1, divisor)
    cap = (v-remainder)*pow(divisor, -1, 32*b) % (32*b)
    value = 0
    for r in range(1, b//2+1):
        if gcd(r, b) != 1:
            continue
        initial = pow(r, -1, b)
        if not initial % 2:
            initial += b
        residue = v*r % (16*b)
        for a in range(initial, 32*b, 2*b):
            if (a <= cap) != (32*b-a <= cap):
                for z in range(1, 16, 2):
                    if b*z < residue:
                        value ^= bit(a*b*(z*z+4))
    return value


def controls(h):
    P = 1 << (h+1)
    direct = Counter()
    for i, v, m in solutions(1, h):
        if v <= 4*m:
            continue
        g = gcd(2*i, P)
        W = P//g
        z = least(v*pow(2*i//g, -1, W), W)
        direct[g, z] ^= bit(v-4*m)
    blocks = events = 0
    layer_masks = []
    for j in range(1, h//2+1):
        g = 1 << j
        crossings, rational, count = route(P, g)
        size = len(crossings)
        for left, right in ((2, 4), (2, 6), (2, 10), (6, size-2)):
            value = boundary(P, g, left) ^ boundary(P, g, right)
            value ^= parity(crossings[left:right])
            assert value == parity(direct[g, z] for z in range(left+1, right, 2))
        row = [parity(crossings[start:start+16]) for start in range(0, size, 16)]
        expected = [parity(direct[g, z] for z in range(start+1, start+16, 2))
                    for start in range(0, size, 16)]
        events += count
        while True:
            assert row == expected
            blocks += len(row)
            if len(row) == 1:
                break
            row = [row[i] ^ row[i+1] for i in range(0, len(row), 2)]
            expected = [expected[i] ^ expected[i+1] for i in range(0, len(expected), 2)]
        assert row[0] == reciprocal(P, g)
        layer_masks.append(row[0])
        W = P//g
        limit = isqrt((2*W-1)//(g*g))
        for b in range(1, limit+1, 2):
            rational ^= rational_prefix(h, g, b)
        assert rational == 0
    print("h, blocks, events, valuation masks", h, blocks, events, bytes(layer_masks).hex(" "))
    return blocks, events


def target():
    h = (L+1)//2
    assert h == 83_048_201
    combined = 0
    for b in range(1, 256, 2):
        actual = rational_prefix(h, 2, b)
        assert actual == by_inverse(h, b)
        combined ^= actual
        if b in (3, 7, 15, 31, 63, 127, 255):
            print("Last odd denominator and cumulative mask", b, f"{combined:02x}")
    cap = pow(2, h+1, 96*37)//37
    marked = [a for a in range(1, 96, 2)
              if a % 3 and any(3*a*c % 32 in (1, 31) for c in (5, 13, 29))]
    assert len(marked) == 12
    print("b=3 last cap and marked remainder", cap, sum(a <= cap for a in marked))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks = [controls(h) for h in range(7, 13)]
    print("Blocks and events", sum(c[0] for c in checks), sum(c[1] for c in checks))
    target()
    print("CPU seconds", round(process_time()-start, 4))
