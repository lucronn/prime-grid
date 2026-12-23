"""Exact Lucas-coordinate controls. Replay with python3 -B verify.py."""

from math import comb, isqrt
from pathlib import Path
import json
import sys

REPORT = Path(__file__).with_name("results.json")


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def lucas(n, b):
    """Coefficient [s^n]Q(s)^b for n>=0 and b>=1."""
    return n >= b and ((n-b) & ~(2*n)) == 0


def check_kernels(size=128):
    # In the forward direction, multiply by Q as a finite binary series.
    terms = [(1 << j)-1 for j in range(1, size.bit_length())]
    power = 1
    mask = (1 << size)-1
    channels = 0
    for b in range(1, size):
        updated = 0
        for term in terms:
            updated ^= power << term
        power = updated & mask
        for n in range(size):
            require(lucas(n,b) == ((power >> n) & 1), "forward kernel")
            inverse = comb(n+b-1, 2*b-1) % 2
            require(inverse == (n >= b and (n-b) & (2*b-1) == 0), "inverse kernel")
            if b%2 == 0:
                continue
            for k in range(3, 7):
                base = 1 << k
                high, low = divmod(n, base)
                j, r = divmod(b, base)
                carry, bits = divmod(2*r-1, base)
                borrow = int(low < r)
                above = high-j-borrow
                value = ((low-r)%base) & bits == 0 and above >= 0 and above & (2*j+carry) == 0
                require(value == inverse, "four-channel decomposition")
                channels += 1
    return dict(pairs=size*(size-1), split_checks=channels)


def transformed(size, arguments):
    """Odd coefficients of a sum of Q^b with positive odd b."""
    out = bytearray(size)
    for b in arguments:
        for n in range(b, size, 2):
            if ((n-b) & ~(2*n)) == 0:
                out[n] ^= 1
    return out


def rank(coeffs, base):
    pivots = {}
    for r in range(1,base,2):
        row = int.from_bytes(coeffs[r:base*base:base], "little")
        while row:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def source(size, exponents):
    out = bytearray(size)
    for b in exponents:
        out[b] ^= 1
    return out


def ranks(d, a, squares, quadratic):
    rows = []
    for k in (6,7,8):
        base = 1 << k
        delta = rank(squares, base)
        theta = rank(quadratic, base)
        dr = rank(d, base)
        ar = rank(a, base)
        require(delta == base//8 and theta >= 7*base//32, "source ranks")
        require(4*dr >= delta and 4*ar >= theta, "inverse rank transfer")
        for series, polynomial, start, stop in (
            (squares, lambda x: x*x, base//4, base//2),
            (quadratic, lambda z: 4*z*z+z, base//16, base//2),
        ):
            pivots = [divmod(polynomial(x),base) for x in range(start+1,stop,2)]
            for i,(high,low) in enumerate(pivots):
                for j,(other,_) in enumerate(pivots):
                    require(series[low+base*other] == (i==j), "identity submatrix")
        rows.append(dict(k=k, delta=delta, d=dr, theta=theta, edge=ar))
    return rows


def zero_windows(d):
    results = []
    for r in range(3,9):
        m = 1 << r
        low = (m-1)**2 + 2
        high = (m+1)**2 - 2
        require(d[low] == d[high] == d[low-2] == 1, "missing endpoint")
        require(not any(d[low+1:high]), "interior nonzero")
        results.append(dict(power=r, below=low, above=high, zeros=high-low-1))
    return results


def raw(n):
    """Parity from a direct count of positive odd/even two-square pairs."""
    count = 0
    for x in range(1, isqrt(n)+1, 2):
        y = isqrt(n-x*x)
        if y and y%2 == 0 and x*x+y*y == n:
            count += 1
    return count % 2


def convolution_row(n, d):
    # The bit at j is the sum of d_(n-4^a*j) over all a>=1.
    row = bytearray(n//4+1)
    power = 4
    while power < n:
        for j in range(1,n//power+1,2):
            row[j] ^= d[n-power*j]
        power *= 4
    return int.from_bytes(row, "little")


def selections(m, d, a):
    slopes = list(range(1,16,2))
    known = {u:raw(1+(u<<m)) for u in slopes}
    columns = []
    position_masks = []
    for u in slopes:
        index = 1 + (u<<m)
        row = convolution_row(index, d)
        expected = 0
        for i,v in enumerate(slopes):
            keep = lucas(index, 1 + (v<<m))
            require(keep == (u >= v and (((u-v)//2) & ~u) == 0), "slope set")
            expected |= int(keep)<<i
        columns.append(row)
        position_masks.append(expected)
    require(position_masks[-1] == 255, "incomplete all-position XOR")
    raw_bits = sum(known[u]<<i for i,u in enumerate(slopes))
    operand = int.from_bytes(d[:len(d)//4+1],"little")
    # The high-j slice of each nonempty combination equals the same edge,
    # with the zero bit at t=0 ignored.
    width = 1 << (m-6)
    edge = int.from_bytes(a[1:width][::-1], "little")
    low_mask = (1 << (8*(width-1)))-1
    seen = set()
    positives = 0
    for subset in range(1,256):
        weights = 0
        combined = 0
        for i in range(len(slopes)):
            if (subset>>i)&1:
                weights ^= position_masks[i]
                combined ^= columns[i]
        seen.add(weights)
        u = slopes[subset.bit_length()-1]
        start = (u << (m-4)) - width + 1
        require((combined >> (8*start)) & low_mask == edge, "wrong final block")
        result = (combined & operand).bit_count()%2
        require(result == (weights & raw_bits).bit_count()%2, "weighted parity")
        positives += result
    require(seen == set(range(1,256)), "noninvertible transform")
    return dict(m=m, raw=[known[u] for u in slopes], one=positives, zero=255-positives,
                all_positions=sum(known.values())%2, final_blocks=len(seen))


def run():
    size = (1 << 16) + 512
    square_exponents = [x*x for x in range(1,isqrt(size-1)+1,2)]
    quadratic_exponents = [4*z*z+z for z in range(-129,130,2) if 4*z*z+z < size]
    d = transformed(size, square_exponents)
    edge = transformed(size, quadratic_exponents)
    checked = 0
    for t in range(1,size//16,2):
        require(edge[t] == d[16*t+1], "edge identity")
        checked += 1
    for t in range(4097,1<<16,256):
        original = sum(lucas(16*t+1,x*x) for x in range(1,isqrt(16*t+1)+1,2))%2
        require(original == edge[t], "large edge sample")
        checked += 1
    return dict(kernels=check_kernels(), windows=zero_windows(d), edge_checks=checked,
                selections=[selections(m,d,edge) for m in range(8,13)],
                ranks=ranks(d,edge,source(size,square_exponents),source(size,quadratic_exponents)))


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "use --record once or no arguments")
    results = run()
    if sys.argv[1:]:
        with REPORT.open("x") as stream:
            json.dump(results,stream,indent=2)
            stream.write("\n")
    require(json.loads(REPORT.read_bytes()) == results, "results changed")
    print(results)
