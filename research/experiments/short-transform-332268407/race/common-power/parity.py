"""Primitive two-square parity over finite arithmetic progressions."""
from collections import Counter
import json
from math import gcd, isqrt
import sys

from pool import A, M, COUNT, HERE, check
from identity import prime


def odd_roots(y, m):
    """All four odd roots of 1-y² modulo 2^m for y divisible by 4."""
    r = 1
    for b in range(3, m):
        if ((r*r + y*y - 1) >> b) & 1:
            r += 1 << (b-1)
    half = 1 << (m-1)
    return r, half-r, half+r, 2*half-r


def lattice(m, a, count):
    X = 1 << m
    check(m%2 == 0 and m >= 4 and a%6 == 1 and (6*count-5)*a<X, "bad range")
    lower = 1+a*X
    step = 6*a*X
    top = lower+(count-1)*step
    all_pairs = [0]*count
    primitive = [0]*count
    for y in range(4, isqrt(top)+1, 4):
        roots = odd_roots(y,m)
        check(len(set(roots))==4 and all((x*x+y*y-1)%X == 0 for x in roots), "wrong roots")
        for x in roots:
            j, residue = divmod(x*x+y*y-lower, step)
            if residue or not 0 <= j < count:
                continue
            all_pairs[j] += 1
            if gcd(x,y)==1:
                primitive[j] += 1
    return all_pairs, primitive


def control(m, a):
    count = ((1<<m)-1-a)//(6*a)+1
    pairs, primitive = lattice(m,a,count)
    truth = []
    extras = []
    for j in range(count):
        n = 1+((6*j+1)*a << m)
        actual = prime(n)
        check(primitive[j]%2 == actual, "parity disagrees with primality")
        if actual:
            truth.append(j)
        elif pairs[j]%2:
            extras.append({"n": n, "pairs": pairs[j], "primitive": primitive[j]})
    # Count the odd batches and isolate a hit in each by bisecting.
    blocks = 0
    for low in range(0, count, 64):
        high = min(count, low+64)
        if not sum(primitive[low:high])%2:
            continue
        blocks += 1
        while high-low > 1:
            mid = (low+high)//2
            if sum(primitive[low:mid])%2:
                high = mid
            else:
                low = mid
        check(low in truth, "bad isolated prime")
    return dict(m=m, a=a, count=count, primes=len(truth), squareful_extra=len(extras),
                example=extras[:1], odd_blocks=blocks,
                primitive_histogram={str(k):v for k,v in sorted(Counter(primitive).items())})


def scaled():
    check(M%4 == 0 and isqrt(A)**2 == A, "need a square multiplier")
    u = 6*COUNT-5
    # If y is divisible by 2^(M/2), x²=1 mod 2^M. Here x < 2^(M-1)-1.
    # Then x=1 and y²=A*u*2^M, so u has to be a square.
    squares = [i for i in range(1,isqrt(u)+1) if i*i%6 == 1]
    # Otherwise x=2^(2d-1)*w+sign with d=v2(y) and w odd. An upper
    # bound on x+1 is (isqrt(A*u)+2)*2^(M/2).
    upper = isqrt(A*u)+2
    h = upper.bit_length()//2
    check(1<<(2*h+1) > upper, "incomplete height bound")
    rows = []
    for offset in (h,h-1):
        d = M//4+offset
        remaining = []
        for w in range(1, 1+upper//(1<<(2*offset-1)), 2):
            for sign in (-1,1):
                # y=2^d v gives v²= -sign*w - 2^(2d-2)w² mod 2^(M-2d).
                if (-sign*w)%8 != 1:
                    continue
                if (-sign*w-pow(2,2*d-2,5)*w*w)%5 not in (0,1,4):
                    continue
                if sign == -1 and isqrt(w)**2 == w:
                    # v²=w mod 2^(M-2d). The only root small enough
                    # is sqrt(w), forcing M=4d-2, impossible since 4|M.
                    check(2*d-2 >= M-2*d and M//2-d+upper.bit_length() < M-2*d-2
                          and 4*d-2 != M, "square case outside bound")
                    continue
                remaining.append((w,sign))
        check(not remaining, "review additional roots")
        rows.append(d)
    top_d = min(rows)-1
    return dict(high_starts=M//2, high_count=len(squares), upper_low_valuation=top_d,
                excluded_valuations=M//2-top_d-1, y_coordinate_bit_length=M//2+upper.bit_length())


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no option")
    rows = [control(m,1) for m in range(4,15,2)]
    rows += [control(m,25) for m in range(10,17,2)]
    stats = {k:sum(row[k] for row in rows) for k in ("count","primes","squareful_extra","odd_blocks")}
    data = dict(controls=rows, stats=stats, full=scaled())
    print(stats, data["full"])
    output = HERE/"parity.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(data,f,indent=2)
            f.write("\n")
    check(json.loads(output.read_bytes())==data,"different parity results")
