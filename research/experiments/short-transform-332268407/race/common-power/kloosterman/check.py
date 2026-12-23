"""Independent count, Fourier data, transfer and class-extraction checks."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial, isqrt, prod
from pathlib import Path
import json
import sys

from flint import arb, ctx, fmpz

from project import Carries, project


def fourier():
    # Directly count ordered eight-tuples by multiplicity.
    rows = {}
    for r in (9,11,13,15):
        modulus = (1<<r)-1
        counts = Counter()
        for indices in combinations_with_replacement(range(r),8):
            power = sum(1<<i for i in indices) % modulus
            if power%2 and power.bit_count() == 2:
                counts[power] += factorial(8)//prod(factorial(m) for m in Counter(indices).values())
        values = [(-counts[1+(1<<i)]**2)%128 for i in range(1,r//2+1)]
        assert values == [60,92,124] + [60]*(r//2-3)
        rows[str(r)] = values
    # Evaluate the curve over F_2 at a=1, then use its two Frobenius roots.
    trace = [2,-1]
    for _ in range(137):
        trace.append((-trace[-1]-2*trace[-2])%512)
    assert trace[9:11] == trace[137:139]
    for r in range(9,137,2):
        numerator = (1-trace[r])%512
        assert numerator%4 == 0
        c = 55*r + 60*comb(r,2) + 96*r - 16*comb(r,3) - 64*comb(r,4)
        assert c%128 == numerator//4
    return rows


def binary_field_counts(r, polynomial):
    # A primitive generator in polynomial basis. Check the entire period.
    size = 1<<r
    x = 1
    orbit = []
    for _ in range(size-1):
        orbit.append(x)
        x <<= 1
        if x >= size:
            x ^= polynomial
    assert x == 1 and set(orbit) == set(range(1,size))
    logs = {x:i for i,x in enumerate(orbit)}
    trace = [0]*size
    for i,a in enumerate(orbit):
        for j in range(r):
            trace[a] ^= orbit[(i<<j)%(size-1)]
        assert trace[a] in (0,1)
    # Walsh transform of Tr(1/x) with respect to the ordinary binary dot
    # product. Nondegeneracy of the trace just permutes the frequencies.
    values = [1] + [1-2*trace[orbit[-logs[a]]] for a in range(1,size)]
    for k in range(r):
        step = 1<<k
        for start in range(0,size,2*step):
            for i in range(start,start+step):
                values[i],values[i+step] = values[i]+values[i+step], values[i]-values[i+step]
    assert values[0] == 0
    return Counter(1-x for x in values[1:])


def parities(r):
    bound = isqrt(4<<r)
    result = {}
    for t in range(1-4*((bound+1)//4),bound+1,4):
        n = (4<<r)-t*t
        assert n%8 == 7
        divisors = prod(e+1 for _,e in fmpz(n).factor())
        result[t] = (divisors//2)%2
    return result


def small_counts():
    stats = Counter()
    isolated = {}
    fields = {9:0x211,11:0x805,13:0x201b,15:0x8003}
    for r in range(9,30,2):
        bits = parities(r)
        stats["factorizations"] += len(bits)
        if r in fields:
            counts = binary_field_counts(r,fields[r])
            assert counts.keys() <= bits.keys()
            assert all(counts[t]%2 == parity for t,parity in bits.items())
            stats["field_elements"] += sum(counts.values())
        for d in (8,16,32,64,128):
            if d == 128 and r != 15:
                continue
            expected = [0]*d
            for t,bit in bits.items():
                expected[((1-t)//4)%d] ^= bit
            row = project(r+2,d)
            table = int(row["table"],16)
            obtained = [int(i==0) ^ (table>>(i%row["period"])&1) for i in range(d)]
            assert expected == obtained and sum(expected) == row["odd_classes"]
            stats["class_bits"] += d
            if d == 1<<((r-1)//2):
                assert expected[0] == bits[1] == int(fmpz((4<<r)-1).is_prime())
                isolated[str(r+2)] = expected[0]
            if r == 11 and d == 16:
                assert expected[0] == 0 and bits[1] == 1
    return dict(stats), isolated


def polynomial_product(x,y,mask):
    # Long multiplication from the high coefficient down.
    z = 0
    for i in reversed(range(y.bit_length())):
        z <<= 1
        if y>>i & 1:
            z ^= x
    return z & mask


@lru_cache(maxsize=None)
def euler(size):
    # E(v) = product over odd n of (1-v^n)^(-mu(n)/n).
    value = 1
    mask = (1<<size)-1
    for n in range(1,size,2):
        factors = fmpz(n).factor()
        if any(e > 1 for _,e in factors):
            continue
        exponent = (-1)**(len(factors)+1)*pow(n,-1,size)%size
        for j in range(exponent.bit_length()):
            if exponent>>j & 1:
                value ^= value << (n<<j)
                value &= mask
    return value


@lru_cache(maxsize=None)
def changes(size):
    # Columns E(v)^i. Invert by ordinary binary elimination.
    e = euler(size)
    columns = {}
    x = 1
    for i in range(size):
        y,label = x,1<<i
        while y.bit_length() in columns:
            v,z = columns[y.bit_length()]
            y ^= v
            label ^= z
        assert y
        columns[y.bit_length()] = y,label
        x = polynomial_product(x,e,(1<<size)-1)
    def solve(row):
        answer = 0
        while row:
            other,label = columns[row.bit_length()]
            answer ^= label
            row ^= other
        return answer
    return solve


def cyclic_factor(classes,coefficient,size):
    # Direct substitution X -> X^coefficient in the cyclic group algebra.
    answer = 0
    for j in range(size):
        if classes>>j & 1:
            answer ^= 1 << ((j*coefficient)%size)
    return answer


def cyclic_product(left,right,size):
    answer = 0
    while right:
        t = right & -right
        shift = t.bit_length()-1
        answer ^= (left<<shift) ^ (left>>(size-shift))
        right ^= t
    return answer & ((1<<size)-1)


def check_large(row):
    gap = row["gap"]
    if gap <= 0:
        assert row["table"] == "0x0" and row["odd_classes"] == 1
        return
    op = Carries(gap)
    size = 1 << (2*gap-1).bit_length()
    weights = euler(size)
    # Verify the eigenvalue certificate from a different starting row.
    v = [0]*gap
    v[min(1,gap-1)] = 1
    for _ in range(gap):
        v = op.advance(v)
    assert v[0] & 1
    # Reconstruct the matrix action by generating source digits m,n,l,k,
    # independently of the stored edges.
    tags = [(n,l,k) for k in range(3) for l in range(5) for n in range(10)
            if 13*n+27*l+55*k < gap]
    w = [0]*gap
    for n,l,k in tags:
        if not all(weights>>i & 1 for i in (n,l,k)):
            continue
        cost = 13*n+27*l+55*k
        for m in range(2*gap):
            if not weights>>m & 1:
                continue
            increment = m+3*n+5*l+9*k
            for i in range(1+((increment+1)%2),gap+1,2):
                j = (increment+i)//2
                if j+cost > gap:
                    break
                w[j-1] ^= v[i-1] << (j-1+cost+op.offset(n,l,k))
    w = [x & op.mask for x in w]
    assert w == op.advance(v)
    # Certify the eigenvector and compute (v[0]/w[0])^gap.
    def times(x,y):
        answer = 0
        while x:
            bit = x & -x
            answer ^= y << (bit.bit_length()-1)
            x ^= bit
        return answer & op.mask
    assert all(times(a,w[0]) == times(b,v[0]) for a,b in zip(v,w))
    def power(value, exponent):
        answer = 1
        for bit in bin(exponent)[2:]:
            answer = times(answer,answer)
            if bit == "1":
                answer = times(answer,value)
        return answer
    normalized = times(power(v[0],gap),power(w[0],size-gap))
    # Reconstruct entirely in the cyclic class basis.
    solve = changes(size)
    inverse = solve(2)
    answer = 0
    for n,l,k in tags:
        packed = (normalized >> op.offset(n,l,k)) % (1<<gap)
        if not packed:
            continue
        shift = size-gap-16*n-32*l-64*k
        poly = packed << shift if shift >= 0 else packed >> (-shift)
        classes = solve(poly)
        for a in range(size):
            if not classes>>a & 1:
                continue
            # Newton identities with the power sums (a,a,B,a).
            e2 = a*(a-1)//2
            e3 = (a*e2-a*a)*pow(3,-1,size*4)%(size*4)
            e4_num = a*e3-a*e2-a
            exponent = 55*a+60*e2-16*e3-16*e4_num
            y = 1 << (exponent%size)
            for count,coefficient in ((n,-(16+64*a)*pow(3,-1,size)),(l,32),(k,64)):
                factor = cyclic_factor(inverse,coefficient,size)
                for _ in range(count):
                    y = cyclic_product(y,factor,size)
            answer ^= y
    expected = sum(int(row["table"],16) << j for j in range(0,size,row["period"]))
    assert expected == answer
    assert row["odd_classes"] == answer.bit_count()*(row["classes"]//size)+1-2*(answer&1)


def main():
    ctx.prec = 160
    ctx.threads = 1
    data = json.loads(Path(__file__).with_name("project.json").read_bytes())
    for row in data:
        check_large(row)
        assert fmpz(row["p"]).is_prime()
    for p in (536870717,536870819):
        q = 8*p+1
        assert fmpz(q).is_prime() and pow(2,p,q) == 1
    scale = {}
    for p in (332268407,337223773):
        r = p-2
        h = (r-1)//2
        w = (h+1)//2
        assert 2*(w-1) <= h-1 and r < 2**30
        bits = (arb(r+1).lgamma()-arb(w+1).lgamma()-arb(r-w+1).lgamma())/arb(2).log()
        scale[str(p)] = dict(h=h,weight=w,log2_floor=int(bits.floor().unique_fmpz()))
    counts,isolated = small_counts()
    result = dict(weight_two=fourier(), controls=counts,isolated=isolated,
                  checked_projections=len(data),scale=scale)
    path = Path(__file__).with_name("check.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result)


if __name__ == "__main__":
    main()
