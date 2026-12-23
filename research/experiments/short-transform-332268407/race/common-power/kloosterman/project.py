"""Class parities from four Teichmüller traces and a binary carry matrix."""
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
import json
import sys


@lru_cache(maxsize=None)
def artin_hasse(length):
    values = [Fraction(1)]
    for n in range(1, length):
        total = sum(values[n-(1 << j)] for j in range(n.bit_length()))
        values.append(total / n)
    assert all(v.denominator % 2 for v in values)
    return tuple(v.numerator % 2 for v in values)


def mul(a, b, mask):
    """Polynomial multiplication over F₂ in a rectangular truncation."""
    if a.bit_count() < b.bit_count():
        a, b = b, a
    value = 0
    while b:
        bit = b & -b
        value ^= a << (bit.bit_length()-1)
        b ^= bit
    return value & mask


def substitute(polynomial, series, mask):
    value = 0
    for i in reversed(range(polynomial.bit_length())):
        value = mul(value, series, mask) ^ ((polynomial >> i) & 1)
    return value


@lru_cache(maxsize=None)
def inverse_parameter(size):
    """V such that the Artin–Hasse series at V(u) equals 1+u."""
    e = sum(value << i for i, value in enumerate(artin_hasse(size)))
    value = 2
    for i in range(2, size):
        bit = 1 << i
        value ^= substitute(e, value, 2*bit-1) & bit
    assert substitute(e, value, (1<<size)-1) == 3
    return value


def transform(row, size):
    """Convert u to X+1 or X to u+1 by a binary subset transform."""
    answer = 0
    for j in range(size):
        if row >> j & 1:
            answer ^= sum(1 << i for i in range(j+1) if i & j == i)
    return answer


def groups(gap):
    for k in range(1+(gap-1)//55):
        for l in range(1+(gap-1-55*k)//27):
            for n in range(1+(gap-1-55*k-27*l)//13):
                yield n,l,k


class Carries:
    def __init__(self, gap):
        self.gap = gap
        self.stride = 2*gap
        self.dim3 = 1+(gap-1)//13
        self.dim5 = 1+(gap-1)//27
        self.mask = sum(((1<<gap)-1) << self.offset(n,l,k) for n,l,k in groups(gap))
        e = artin_hasse(2*gap+1)
        self.edges = [[] for _ in range(gap)]
        for i in range(1, gap+1):
            for n,l,k in groups(gap):
                if not e[n] or not e[l] or not e[k]:
                    continue
                cost = 13*n+27*l+55*k
                for j in range(1, gap+1-cost):
                    m = 2*j-i-3*n-5*l-9*k
                    if m >= 0 and e[m]:
                        shift = j-1 + cost + self.offset(n,l,k)
                        self.edges[i-1].append((j-1, shift))

    def offset(self, n, l, k):
        # Mixed-radix overflow in n or l already costs at least gap degrees.
        return self.stride * (n+self.dim3*(l+self.dim5*k))

    def advance(self, row):
        new = [0]*self.gap
        for value, edges in zip(row, self.edges):
            if value:
                for target, shift in edges:
                    new[target] ^= value << shift
        return [v & self.mask for v in new]

    def trace(self, r):
        answer = 0
        for j in range(self.gap):
            row = [0]*self.gap
            row[j] = 1
            for _ in range(r):
                row = self.advance(row)
            answer ^= row[j]
        return answer

    def leading(self):
        """Trace at r = D-gap ≥ gap for a power of two D."""
        row = [1] + [0]*(self.gap-1)
        for _ in range(self.gap):
            row = self.advance(row)
        numerator = row[0]
        for _ in range(self.gap):
            row = self.advance(row)
        denominator = row[0]
        # Invert the unit denominator using Frobenius squaring.
        assert denominator & 1
        answer = numerator
        while denominator != 1:
            answer = mul(answer, denominator, self.mask)
            denominator = mul(denominator, denominator, self.mask)
        return answer


def convert(trace, op, size):
    """Restore the original class parameter for each trace."""
    mask = (1<<size)-1
    inv3 = pow(3,-1,size)
    v = inverse_parameter(size)
    def parameter(coefficient):
        argument = transform(1 << (coefficient % size),size) ^ 1
        return substitute(v,argument,mask)
    v3 = [parameter(-(16+64*a)*inv3) for a in range(max(1,size//64))]
    v5 = parameter(32)
    v9 = parameter(64)
    result = 0
    r = size-op.gap
    for n,l,k in groups(op.gap):
        block = (trace >> op.offset(n,l,k)) & ((1<<op.gap)-1)
        if not block:
            continue
        shift = r-16*n-32*l-64*k
        if shift < 0:
            assert block % (1 << (-shift)) == 0
            block >>= -shift
        else:
            block <<= shift
        profile = transform(substitute(block,v,mask),size)
        permuted = [0]*len(v3)
        for a in range(size):
            if profile >> a & 1:
                psi = (55+(16+64*a)*inv3)*a + 60*comb(a,2) - 16*comb(a,3) - 64*comb(a,4)
                permuted[a%len(v3)] ^= 1 << (psi % size)
        term = 0
        for classes, scale in zip(permuted,v3):
            part = transform(classes,size)
            for _ in range(n):
                part = mul(part,scale,mask)
            term ^= part
        for _ in range(l):
            term = mul(term,v5,mask)
        for _ in range(k):
            term = mul(term,v9,mask)
        result ^= term
    return transform(result,size)


def project(p, d):
    r = p-2
    assert r >= 9 and r%2 and d > 0 and d & (d-1) == 0
    gap = d-r
    if gap <= 0:
        return dict(p=p, classes=d, gap=gap, period=1, table="0x0", odd_classes=1)
    if gap > 125:
        raise ValueError("higher Fourier weights needed")
    op = Carries(gap)
    trace = op.leading() if r >= gap else op.trace(r)
    # Work at the smallest sufficient power of two. The omitted prefix
    # contributes one copy of this table per period.
    size = min(d,1 << (2*gap-1).bit_length())
    table = convert(trace,op,size)
    while size > 1 and table >> (size//2) == table % (1 << (size//2)):
        size //= 2
        table %= 1<<size
    count = table.bit_count() * (d//size)
    # Remove the artificial a=0 term in class zero.
    count += 1-2*(table & 1)
    return dict(p=p, classes=d, gap=gap, period=size, table=hex(table), odd_classes=count)


def main():
    d = 1 << 29
    rows = []
    for p in (332268407,337223773,536870717,536870909,536870879,536870869,536870849,536870839,536870819):
        row = project(p,d//2 if p <= 536870717 else d)
        assert all(p%i for i in range(2,isqrt(p)+1))
        row["odd_in_zero_class"] = not (int(row["table"],16) & 1)
        rows.append(row)
    path = Path(__file__).with_name("project.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(rows,out,indent=2)
            out.write("\n")
    assert rows == json.loads(path.read_bytes())
    print(rows)


if __name__ == "__main__":
    main()
