"""Universal logarithmic trace coefficients and the class-zero bit."""
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json
import sys

from project import artin_hasse, mul


def valuation(n):
    return (n & -n).bit_length() - 1


@lru_cache(maxsize=None)
def coefficients(bits):
    """Compute -[X^m] log B / 4 at the last required doubling of each odd index."""
    bits = max(3, bits)
    bound = 1 << (bits-2)
    modulus = 1 << (2*bits)
    # B_m = 4^m / m!^2. Its odd part only needs an odd factorial.
    b = [1]
    odd_factorial = 1
    for m in range(1, bound+1):
        odd_factorial = odd_factorial * (m >> valuation(m)) % modulus
        b.append((pow(odd_factorial, -2, modulus) << (2*m.bit_count())) % modulus)
    # Compute the coefficients of -X B'/B and divide at the end.
    theta = [0]
    result = {}
    for m in range(1, bound+1):
        value = -m*b[m] - sum(theta[j]*b[m-j] for j in range(1, m))
        theta.append(value % modulus)
        if m <= bound//2:
            continue
        shift = valuation(m)
        odd = m >> shift
        assert value % (4 << shift) == 0
        residue = ((value >> (shift+2)) * pow(odd, -1, 1<<bits)) % (1<<bits)
        expected = odd.bit_length()-1 + 3*(odd.bit_count()-1)
        assert (valuation(residue) if residue else bits) == min(expected,bits)
        if residue:
            result[odd] = residue
    return result


class Transfer:
    """The carry matrix acts on a row by multiplication and a digit extraction."""

    def __init__(self, gap):
        self.gap = gap
        self.e = [m for m,bit in enumerate(artin_hasse(2*gap+1)) if bit]
        self.positive = self.e[1:]
        self.factors = []
        for n,c in sorted(coefficients((2*gap-1).bit_length()).items()):
            for b in range(c.bit_length()):
                if c >> b & 1 and 0 < (1 << b)-n < gap:
                    self.factors.append(((1 << b)-n, n))
        self.factors.sort(reverse=True)

    def product(self, series):
        # series[k] packs the powers of x in [v^k] of the input.
        # For each nonconstant factor, descending k keeps the old coefficients.
        size = len(series)
        for cost,n in self.factors:
            for k in reversed(range(cost,size)):
                value = series[k]
                for m in self.positive:
                    if m*cost > k:
                        break
                    value ^= series[k-m*cost] << (m*n)
                series[k] = value
        for k,poly in enumerate(series):
            series[k] = self.multiply_e(poly)

    def multiply_e(self, poly):
        if not poly:
            return 0
        value = 0
        for m in self.e:
            value ^= poly << m
        return value

    def unit(self):
        """Power series eigenvalue of M congruent to one, via a left eigenvector."""
        history = [[] for _ in self.factors]
        eigenvector = []
        product = []
        rho = 1
        for k in range(self.gap):
            # Normalize f_1=1. Resolve (rho*f)_j from earlier product rows
            # for j >= 2, and then use column 1 to read the next bit of rho.
            row = 2 if k == 0 else 0
            for j in range(2,k+2):
                row |= ((product[k+1-j] >> (2*j)) & 1) << j
            for h in range(1,k):
                if rho >> h & 1:
                    row ^= eigenvector[k-h]
            eigenvector.append(row)
            for (cost,n),prev in zip(self.factors,history):
                prev.append(row)
                for m in self.positive:
                    if m*cost > k:
                        break
                    row ^= prev[k-m*cost] << (m*n)
            product.append(self.multiply_e(row))
            rho |= ((product[k] >> 2) & 1) << k
        return rho

    def first_returns(self, r, start, size):
        # The shift v^(start-1) per step is charged outside this calculation.
        rows = [1<<start] + [0]*(size-1)
        returns = [0]
        for step in range(1,r+1):
            self.product(rows)
            returns.append(sum(((row >> (2*start)) & 1) << k for k,row in enumerate(rows)))
            if step == r:
                break
            following = [0]*size
            for k,row in enumerate(rows):
                for delta in range(1,min(size-k,(row.bit_length()+1)//2-start)):
                    j = start+delta
                    if row >> (2*j) & 1:
                        following[k+delta] |= 1 << j
            rows = following
        return returns

    def trace(self, r):
        # Eliminate one carry at a time. The pivot is one plus the series of
        # first returns. The logarithmic derivative of the determinant gives
        # all cyclic words with their correct multiplicities.
        answer = 0
        for start in range(1,2+(self.gap-1)//r):
            shift = (start-1)*r
            size = self.gap-shift
            mask = (1<<size)-1
            returns = self.first_returns(r,start,size)
            powers = [0]
            for step in range(1,r+1):
                value = returns[step] if step % 2 else 0
                for i in range(1,step):
                    value ^= mul(powers[i],returns[step-i],mask)
                powers.append(value)
            answer ^= powers[r] << shift
        return answer


def stable_trace(rho, gap):
    """rho^(-gap) modulo v^gap, using the next power of two."""
    size = 1 << (gap-1).bit_length()
    mask = (1<<gap)-1
    answer = 1
    for digit in bin(size-gap)[2:]:
        answer = mul(answer,answer,mask)
        if digit == "1":
            answer = mul(answer,rho,mask)
    return answer


def zero(trace,gap):
    # v E'(v)/E(v) = v + v² + v⁴ + ...
    parity = 1
    for j in range(gap.bit_length()):
        parity ^= trace >> (gap-(1<<j)) & 1
    return parity


def main():
    size = 1 << 29
    gap_limit = 1023
    rho = Transfer(gap_limit).unit()
    stable = []
    for gap in range(1,gap_limit+1,2):
        if gap < 127 and gap not in (5,35,45,65,75,95):
            continue
        p = size-gap+2
        if any(p%i == 0 for i in range(3,isqrt(p)+1,2)):
            continue
        trace = stable_trace(rho, gap)
        stable.append(dict(p=p, gap=gap, zero=zero(trace,gap)))
    isolated = []
    for p in (11,13,15,17,19,21):
        r = p-2
        d = 1 << ((r-1)//2)
        gap = d-r
        trace = Transfer(gap).trace(r)
        isolated.append(dict(p=p,classes=d,zero=zero(trace,gap),trace=hex(trace)))
    result = dict(classes=size,stable_precision=gap_limit,rho=hex(rho),
                  stable=stable,isolated=isolated)
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(len(stable),stable[-1],isolated)


if __name__ == "__main__":
    main()
