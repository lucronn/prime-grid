"""Screen all factors supported by short differences in the balanced exponent grid."""
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_parallel_sqperiod import COMBINED_DIGEST, TRIAL, repeat_hits
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, ROWS, WIDTH
from grid_parallel_sqsplits import strips, v_at
from grid_radial_chirp import geometric_blocks, triangle
from proth_diffusion_auxtrace import floor_sum

SCALE = 1 << 64
LENGTH = 180
SURVIVORS = 7_146_174
GAP_DIGEST = "63da2ec717892a1cd355d444d070c9bf058000ee8977d3fd547faae7ef77cf9f"
BITS = Path(__file__).with_suffix(".bits")
BITS_DIGEST = "f0be51175ba247ea29887eef653f63eb01ef7b3a10ff21ce3634156ddedbe235"


def survivor_flags():
    """Read one verified byte per position, with r=1 at index zero."""
    data = BITS.read_bytes()
    if sha256(data).hexdigest() != BITS_DIGEST:
        raise ValueError("Unexpected balanced-grid survivor data")
    return np.unpackbits(np.frombuffer(data,dtype=np.uint8),bitorder="little")[:LAST]


def pack_survivors(mask):
    """In increasing r, set bit r-1 exactly when the position remains unresolved."""
    flags = np.equal(mask.T,0,order="C").ravel()[:LAST]
    assert np.count_nonzero(flags) == SURVIVORS
    return np.packbits(flags,bitorder="little").tobytes()


def outputs(start, step, modulus, width, rows):
    """Row products scaled by (step^width)^(-triangle(j)), a unit for the gcd."""
    ring = fmpz_mod_poly_ctx(modulus)

    def product(n):
        if n == 1:
            return ring([1, -start])
        half = n//2
        base = product(half)
        jump = pow(step, half, modulus)
        power = fmpz(1)
        shifted = []
        for c in base.coeffs():
            shifted.append(int(c)*power % modulus)
            power = power*jump % modulus
        out = base*ring(shifted)
        if n % 2:
            out *= ring([1, -(start*jump**2 % modulus)])
        return out

    def triangle_powers(w, n):
        # w^(i(i-1)/2) via two modular multiplications per step.
        value = ratio = fmpz(1)
        for _ in range(n):
            yield value
            value = value*ratio % modulus
            ratio = ratio*w % modulus

    poly = product(width)
    jump = pow(step, width, modulus)
    pos = list(triangle_powers(jump, width+2))
    neg = list(triangle_powers(pow(jump,-1,modulus), max(rows,width+2)))
    # T(k-i)=T(k)+T(i+1)-i*k. All powers of jump are units.
    left = ring([int(poly[i])*pos[i+1] % modulus for i in range(width+1)])
    right = ring(neg[width+1:1:-1]+neg[:rows])
    convolution = left*right
    return [fmpz(int(convolution[width+j])) for j in range(rows)]


def gap_values(length):
    """Two possible differences of floor(beta*r) at each positive shift."""
    for s in range(1,length+1):
        t = LOWER*s//SCALE
        for rise in (t,t+1):
            yield s, rise, abs(fmpz(3)**(4*s) - (fmpz(1) << (4*s+8*rise)))


def remove_small(gaps, cutoff):
    """One primorial removes every already-tested prime power from each gap."""
    gaps = tuple(gaps)
    common = fmpz(1)
    for _,_,f in gaps:
        common *= f
    small = common.gcd(fmpz.primorial_ui(cutoff))
    while True:
        reduced = common // small
        if reduced.gcd(small) == 1:
            break
        small = common.gcd(small*small)
    for s,t,f in gaps:
        remain = f//f.gcd(small)
        if remain > 1:
            yield s,t,remain


def stride_coordinates(s,t,end):
    """Compute a primitive direction and the enclosing interval of line numbers."""
    multiplicity = gcd(s,t)
    a,b = s//multiplicity,t//multiplicity
    x = (-pow(b,-1,a)) % a
    y = (1+b*x)//a
    assert a*y-b*x == 1
    drift = LOWER*a-SCALE*b
    ends = drift, drift*end
    first = -((a*(SCALE-1)-min(ends))//SCALE)
    last = max(ends)//SCALE
    return multiplicity,a,b,x,y,drift,first,last


def line_positions(geometry, d, end):
    _,a,b,x,y,drift,_,_ = geometry
    low, high = SCALE*d, SCALE*d+a*(SCALE-1)
    if drift < 0:
        low,high,drift = -high,-low,-drift
    left = max(1,-((-low)//drift))
    right = min(end,high//drift)
    r0 = left + (x*d-left)%a
    for r in range(r0,right+1,a):
        k = (LOWER*r)//SCALE
        assert a*k-b*r == d and y*r-x*k == (r-x*d)//a
        yield r,k


def scan_gap(s,t,modulus,height=HEIGHT,end=LAST):
    """One collective product for all divisors of the reduced gap, then refine its hits."""
    geo = stride_coordinates(s,t,end)
    mult,_,_,x,y,_,first,last = geo
    c = 36*pow(fmpz(2),4*height,modulus) % modulus
    w = pow(fmpz(3),4*x,modulus)*pow(fmpz(2),-4*x-8*y,modulus) % modulus
    step = pow(w,mult,modulus)
    start = pow(-c,mult,modulus)*pow(step,first,modulus) % modulus
    length = last-first+1
    width = isqrt(length)
    rows = (length+width-1)//width
    products = outputs(start,step,modulus,width,rows)
    hits = {}
    lines = 0
    for j,output in enumerate(products):
        factor = output.gcd(modulus)
        if factor == 1:
            continue
        lo = j*width
        term = start*pow(step,lo,factor) % factor
        for i in range(lo,min(lo+width,length)):
            g = factor.gcd(1-term)
            if g > 1:
                lines += 1
                for r,k in line_positions(geo,first+i,end):
                    v = height-r-2*k
                    n = 1+36*pow(3,4*r,g)*pow(2,4*v,g)
                    actual = g.gcd(n)
                    if actual > 1:
                        hits[r] = int(actual)
            term = term*step % factor
    return hits,length,lines


def controls():
    checks = 0
    for m in (7, 49, 91, 1009, 13**3 * 37):
        for width in (1,2,3,4,9,14):
            rows = width+3
            step, start, modulus = fmpz(2), fmpz(7), fmpz(m)
            jump = pow(2,width,m)
            blocks = outputs(start,step,modulus,width,rows)
            terms = [-7*pow(2,i,m) % m for i in range(width)]
            reference, _ = geometric_blocks(terms, jump, m, rows)
            e = max(triangle(width+1),triangle(rows-1))
            for j,block in enumerate(blocks):
                direct = prod(1-7*pow(2,j*width+i,m) for i in range(width)) % m
                assert block*pow(jump,triangle(j),m) % m == direct
                assert block*pow(jump,e,m) % m == reference[j]
                checks += 1
    print("Geometric block checks",checks)

    hits = comparisons = 0
    for h,end in ((99,49),(401,200)):
        labels = {}
        for r in range(1,end+1):
            v = h - ((3**r).bit_length()-1)
            if (r+v) % 2 == 0:
                v += 1
            labels[r] = 1+36*(2**v*3**r)**4
        for s,t,f in gap_values(25):
            found,_,_ = scan_gap(s,t,f,h,end)
            for r,n in labels.items():
                assert found.get(r,1) == gcd(n,f)
                comparisons += 1
            hits += len(found)
    print("Direct label gcd comparisons and positive gcds",comparisons,hits)


def position(r):
    return (r-1)%ROWS,(r-1)//ROWS


def apply_gaps(mask):
    """Return a new survivor mask. A newly proved composite gets bit 3."""
    assert sha256(mask).hexdigest() == COMBINED_DIGEST
    assert floor_sum(LAST,SCALE,LOWER+1,LOWER+1) == floor_sum(LAST,SCALE,LOWER,LOWER)
    start = process_time()
    gaps = list(remove_small(gap_values(LENGTH),TRIAL))
    widths = lengths = lines = incidences = 0
    fresh = set()
    for s,t,f in gaps:
        found,length,positive = scan_gap(s,t,f)
        lengths += length
        width = isqrt(length)
        widths += width+(length+width-1)//width
        lines += positive
        incidences += len(found)
        for r,divisor in found.items():
            assert divisor > TRIAL and f%divisor == 0
            assert (1+36*pow(3,4*r,divisor)*pow(2,4*v_at(r),divisor)) % divisor == 0
            if not mask[position(r)]:
                fresh.add((r,divisor))
    print("Nontrivial gaps, line numbers, width+rows, positive lines, incidences, CPU seconds",
          len(gaps),lengths,widths,lines,incidences,round(process_time()-start,4))

    # Independently rescan all original strips at each newly useful divisor.
    grid = tuple(strips())
    divisors = sorted({p for _,p in fresh})
    expected = set()
    for p in divisors:
        assert fmpz(p).is_prime()
        for r in repeat_hits(p,grid):
            if not mask[position(r)]:
                expected.add((r,p))
    assert expected == fresh
    answer = np.array(mask,copy=True)
    for r,_ in fresh:
        answer[position(r)] = 8
    remaining = LAST-np.count_nonzero(answer)
    assert remaining == SURVIVORS
    print("Distinct primes, fresh incidences, distinct exclusions, largest factor and address",
          len(divisors),len(fresh),len({r for r,p in fresh}),max((p,r) for r,p in fresh))
    print("Surviving labels, candidate pairs at gap <= 180 before screening",
          remaining,LENGTH*LAST - LENGTH*(LENGTH+1)//2)
    digest = sha256(answer).hexdigest()
    assert digest == GAP_DIGEST
    print("SHA-256",digest)
    return answer


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    from grid_parallel_sqlines import replay
    ctx.threads = 1
    ctx.prec = 128
    controls()
    with TemporaryDirectory() as folder:
        mask = apply_gaps(replay(Path(folder), TRIAL))
        assert pack_survivors(mask) == BITS.read_bytes()
    flags = survivor_flags()
    assert flags.sum() == SURVIVORS
    print("Survivors in each half",flags[:LAST//2].sum(),flags[LAST//2:].sum())
