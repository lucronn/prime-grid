"""Power-of-two square cutoff via paired residues and sparse radius expansions."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L


H = (L+1)//2


def bands(h, d):
    """A whole interval of t has the same initial Catalan terms divisible by 16n."""
    t = a = 0
    limit = (h-2)//2
    while t <= limit:
        end = min(limit, ((2*a+1)*h+2)//(4*a+3))
        skip = ((2*a+1)*h-2*(a+1)*(1+d))//(4*a+3)
        single = (h-1-(a+2)*(d+1))//2
        if t > single:
            yield "dense", a, t, limit
            return
        if t <= min(skip, end):
            yield "skip", a, t, min(skip, end)
        if max(skip+1, t) <= min(single, end):
            yield "one", a, max(skip+1, t), min(single, end)
        if end > max(single, skip):
            yield "dense", a, max(single, skip)+1, limit
            return
        t = end+1
        a += 1


def catalan(a):
    return fmpz.bin_uiui(2*a, a)//(a+1)


def single_term(h, t, a, n):
    """Floor of the first omitted term in the square root deficit."""
    b = h-2*t-1
    p = (2*b+2)*(a+1)-(h-t)-1
    value = catalan(a)*fmpz(n)**(2*a+2)
    return value >> p if p >= 0 else value << -p


def split(lo, hi, step, ratio=1):
    """Catalan ratios times n² and the weighted finite sum over [lo, hi)."""
    if hi-lo == 1:
        return fmpz((4*lo-2)*ratio), fmpz(lo+1), fmpz(lo+1)
    mid = (lo+hi)//2
    left, left_d, head = split(lo, mid, step, ratio)
    right, right_d, tail = split(mid, hi, step, ratio)
    out = ((head*right_d) << ((hi-mid)*step))+left*tail
    return left*right, left_d*right_d, out


def unit_deficit(h, t, n=1):
    """Certify the floor of the radius deficit divided by n, modulo 16."""
    b = h-2*t-1
    u = h-t
    step = 2*b+2
    a = (u-3)//step
    decay = 2*(b-(n-1).bit_length())
    assert decay > 0 and a >= 0
    end = (u+decay-1)//decay+1
    _, den, total = split(a+1, end+1, step, n*n)
    value, rem = divmod(catalan(a)*fmpz(n)**(2*a+1)*total, den)
    assert not rem
    bits = step*end-u-1
    tail = fmpz(1) << max(0, bits+u-decay*(end+1))
    lower = value >> bits
    upper = (value+tail-1) >> bits
    assert lower == upper
    return int(lower % 16)


def root_mod(h, t, n):
    b = h-2*t-1
    radicand = (fmpz(4)**b-n*n) << (2*t+2)
    root = radicand.isqrt()
    assert 0 <= radicand-root*root <= 2*root
    return int(root % (16*n))


def parity(h, t, n, remainder):
    """Tiny n controls and the complete last two layers."""
    period = 16*n
    target = pow(4, h-t, 32*n)
    offset = pow(4, t+1, 32)*n*n
    residues = [r for r in range(1, period//2, 2)
                if (target-r*r-offset) % (32*n) in (n, 31*n)]
    return sum(r <= remainder < period-r for r in residues) % 2


def controls():
    residues = sparse = dense = 0
    for h in range(4, 16):
        for t in range((h-2)//2+1):
            b = h-2*t-1
            for n in range(1, min(1 << b, 32), 2):
                rest = 1 << (2*(h-t))
                bound = isqrt(rest-(n*n << (2*t+2)))
                direct = 0
                for j in range(1, bound+1, 2):
                    v, rem = divmod(rest-j*j, n)
                    if not rem and (v-(n << (2*t+2))) % 32 in (1, 31):
                        direct ^= 1
                assert direct == parity(h, t, n, bound % (16*n))
                residues += 1
    for h in (31, 56, 127, 500, 2001, 8192):
        for d in (0, 3, 9):
            seen = 0
            for kind, a, lo, hi in bands(h, d):
                assert lo == seen
                seen = hi+1
                for t in range(lo, hi+1):
                    b = h-2*t-1
                    if kind == "dense":
                        if not d and b >= 8:
                            assert 15-unit_deficit(h, t) == root_mod(h, t, 1)
                            dense += 1
                        continue
                    for n in {1, max(1, (1 << d)-1)}:
                        assert n < 1 << b
                        val = single_term(h, t, a, n) if kind == "one" else 0
                        predicted = (pow(2, h-t, 16*n)-1-int(val % (16*n))) % (16*n)
                        assert predicted == root_mod(h, t, n)
                        sparse += 1
            assert seen == h//2
    print("Direct residue, sparse and dense radius controls", residues, sparse, dense)


def upper_layers():
    # Reuse the certified A=15 residue mod 64 in proth_diffusion_triangularpair.md.
    last = (H-2)//2
    assert last == 41_524_099 and H-2*last-1 == 2
    assert parity(H, last, 1, 15) == 0
    tail = {}
    for b in (4, 6):
        t = (H-b-1)//2
        outputs = {}
        for n in ((1, 7, 9, 15) if b == 4 else (1,)):
            remainder = root_mod(H, t, n)
            outputs[n] = remainder, parity(H, t, n, remainder)
        print("b, odd part, radius residue and parity", b, outputs)
        tail[b] = outputs[1][1]
    return tail[4]+tail[6]


def target():
    for d in (0, 20):
        sizes = Counter()
        for kind, _, lo, hi in bands(H, d):
            sizes[kind] += hi-lo+1
        assert sum(sizes.values()) == H//2
        print("d, radius layers", d, dict(sizes))
    hits = Counter()
    for kind, a, lo, hi in bands(H, 0):
        if kind == "skip":
            continue
        for t in range(lo, hi+1):
            b = H-2*t-1
            if b < 8:
                break
            if kind == "one":
                residue = 15-int(single_term(H, t, a, 1) % 16)
            else:
                residue = 15-unit_deficit(H, t)
            assert t >= 2
            hits[kind] += int(1 <= residue <= 14)
    assert hits == {"one": 1974, "dense": 2015}
    hits["last three"] = upper_layers()
    print("n=1 odd layers, total and parity", dict(hits), sum(hits.values()),
          sum(hits.values()) % 2)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    target()
    print("CPU seconds", round(process_time()-begin, 4))
