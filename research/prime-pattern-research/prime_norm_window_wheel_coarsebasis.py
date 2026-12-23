"""Group adjacent vertical blocks, retaining one thin line on each short image."""

from collections import Counter
from math import isqrt
from random import Random

import prime_norm_window_wheel_skipblocks as block
from prime_norm_window_wheel_shortgate import occurrences


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def move(x, y, k):
    return tuple(a+k*b for a, b in zip(x, y))


def reduce_image(a, b):
    # Each column carries the two original coordinates behind its image.
    while True:
        if dot(a,a) > dot(b,b):
            a, b = b, a
        n = dot(a,a)
        if 2*abs(dot(a,b)) <= n:
            return (a,b) if det(a,b) > 0 else (a, tuple(-x for x in b))
        b = move(b, a, -((2*dot(a,b)+n)//(2*n)))


def line_points(origin, a, b, limits):
    area = det(a,b)
    radius = abs(a[1])*limits[0]+abs(a[0])*limits[1]
    assert 2*radius < area
    offset = det(a,origin)
    row = (area//2-offset)//area
    if abs(offset+row*area) > radius:
        return
    start = move(origin,b,row)
    lo, hi = None, None
    for value, step, limit in zip(start, a, limits):
        if not step:
            if abs(value) > limit:
                return
            continue
        if step < 0:
            value, step = -value, -step
        lower = block.ceildiv(-limit-value, step)
        upper = (limit-value)//step
        lo = lower if lo is None else max(lo,lower)
        hi = upper if hi is None else min(hi,upper)
    for k in range(lo, hi+1):
        yield move(start,a,k)[2:]


def centered(x, m):
    return (x+m//2) % m-m//2


def family(v, width, radix, digit, common, z0, bits, stats):
    """Compile long forms once, including exact coefficients retained for the oracle."""
    coarse = v//radix
    h = v//digit
    n0 = block.low_root(common-z0*(9*z0-2), v.bit_length()-1)
    alpha, beta = 4*n0+1, 18*z0-2
    inv = pow(alpha, -1, coarse)
    slope = -inv*beta % coarse
    p,q,s,t = block.basis(slope,coarse)
    if (p*p+q*q)*radix**4 < width**2:
        return None
    e = (common-block.norm(n0,z0))//v
    terms = (e,-(alpha//radix),-(beta//radix),-1,-(coarse//radix),h)
    full = []
    for term in terms:
        target = term*inv % coarse
        x, y = centered(t*target,coarse), centered(-q*target,coarse)
        u = (p*x+s*y)//coarse
        w = (q*x+t*y)//coarse
        assert (alpha*u+beta*w-term) % coarse == 0
        full.append((u,w,(alpha*u+beta*w-term)//coarse))
    full.extend(((p,q,(alpha*p+beta*q)//coarse),(s,t,(alpha*s+beta*t)//coarse)))
    precision = max(radix*radix,digit) << 64
    mod = radix << bits
    cap = 64*(radix*radix+digit)
    limits = (precision//2+(precision >> 40),precision//4+(precision >> 40),cap,cap)
    short = []
    for u,w,quotient in full:
        stats["rounded"] += bool((u*precision)%width or (w*precision)%width)
        short.append((u*precision//width,w*precision//width,u%mod,w%mod,quotient%mod))
    metadata = n0//coarse, slope%radix, alpha%radix, beta%radix
    return n0, full, (short, metadata, limits, mod)


def combine(columns, weights):
    return tuple(sum(c*x for c,x in zip(row, weights)) for row in zip(*columns))


def sibling(compiled, j, radix):
    short, (base, slope, alpha, beta), limits, mod = compiled
    i = (base+slope*j) % radix-base
    delta, rem = divmod(alpha*i+beta*j,radix)
    assert rem == 0
    shifts = (1,i,j,delta,2*i*i+9*j*j)
    initial = combine(short[:5],shifts)
    xcol, ycol = short[-2:]

    def residue(col):
        return (col[4]+4*i*col[2]+18*j*col[3]) % mod

    x, y = residue(xcol), residue(ycol)
    swap = not (x & 1)
    if swap:
        x, y = y, x
    inverse = pow(x,-1,radix)

    def image(a,b):
        if swap:
            a,b = b,a
        return a*xcol[0]+b*ycol[0], a*xcol[1]+b*ycol[1], a,b

    first, second = reduce_image(image(radix,0),image(-y*inverse % radix,1))

    def sites(c):
        origin = move(initial,short[5],c)
        offset = image(-residue(origin)*inverse % radix,0)
        translated = move(offset,origin[:2]+(0,0),1)
        for a,b in line_points(translated,first,second,limits):
            value = move(move(origin,xcol,a),ycol,b)
            high, rem = divmod(residue(value),radix)
            assert rem == 0
            quad = 2*value[2]**2+9*value[3]**2
            code = (high+quad) % (mod//radix)
            yield shifts+(c,a,b), code, high, value[4]%mod
    return sites


def check(v,width,radix,digit,common,blocks,bits,panels):
    coarse = v//radix
    stats = Counter()
    for z0 in blocks:
        batch = family(v,width,radix,digit,common,z0,bits,stats)
        stats["families"] += 1
        if batch is None:
            stats["exception"] += 1
            if v.bit_length() > 100:
                continue
        for j in range(radix):
            z = z0+coarse*j
            _, _, oracle = block.setup(v,v//digit,width,common,z)
            if batch is None:
                for c in panels:
                    for n0,z1 in oracle(c):
                        assert (block.norm(n0,z1)-common-c*v*v//digit) % (v*v) == 0
                        stats["fallback sites"] += 1
                continue
            n0, full, compact = batch
            sites = sibling(compact,j,radix)
            for c in panels:
                expected = set(oracle(c))
                got = set()
                for coeffs, code, linear, unmixed in sites(c):
                    u,w,_ = combine(full,coeffs)
                    n,z1 = n0+coeffs[1]*coarse+u*v, z+w*v
                    high, rem = divmod(block.norm(n,z1)-common-c*v*v//digit,v*v)
                    assert rem == 0 and code == high % (1 << bits)
                    stats["codes"] += 1
                    stats["carry needed"] += coeffs[3] != 0
                    stats["mixed needed"] += unmixed != linear*radix
                    stats["quadratic needed"] += code != linear
                    stats["negative"] += high < 0
                    seeds = (73*c+313,17+j*29)
                    hits = sum((((seeds[0]+k*seeds[1]) >> 2) % (1 << bits)) == code
                               for k in range(7))
                    assert hits == occurrences(seeds,code,bits,2,7)
                    stats["passes"] += hits != 0
                    if -width//2 <= u < width//2 and -width//4 <= w < width//4:
                        assert (n,z1) not in got
                        got.add((n,z1))
                    else:
                        stats["exterior"] += 1
                assert expected == got
                stats["sites"] += len(expected)
    print("bits", v.bit_length()-1, "group", radix, dict(stats))
    return stats


def physical():
    for b in (8,32,64,128,512,960):
        # 1/R regular setups, plus at most 3/R^3 individual fallbacks.
        frac = 1+3/(1 << (2*b))
        total = frac+85*2**-29
        shift = 110730941-b
        assert shift >= 2*b and b < 1919
        assert max(2*b,1919)+64 < 2000
        print("group bits", b, "setup exponent", shift, "gate", b+80,
              "long/U", f"{total:.10f}", "83-bit long/V", f"{85*2**-32:.9g}")


if __name__ == "__main__":
    small = Counter()
    for v, width, radix, digit in ((512,16,2,4),(2048,32,4,8)):
        small += check(v,width,radix,digit,17+v+3*v*v,range(v//radix),5,
                       (0,1,digit-1,1))
    assert all(small[k] for k in ("exception","fallback sites","carry needed",
                                 "mixed needed","quadratic needed","exterior","passes"))
    rng = Random(6419)
    v, width, radix, digit = 1 << 161, 1 << 80, 8, 16
    large = Counter()
    for _ in range(8):
        z0 = rng.randrange(v//radix)
        n = rng.randrange(v)+2*v
        z = z0+3*(v//radix)-v
        common = block.norm(n,z)-v*v//digit
        large += check(v,width,radix,digit,common,[z0],83,(0,1,3))
    assert large["rounded"] and large["sites"] >= 8-large["exception"]
    physical()

