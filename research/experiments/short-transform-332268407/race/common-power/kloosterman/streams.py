"""Binary section tables for the target group in the point-count test."""
import json
from pathlib import Path
import sys

from unit import coefficients
from check import euler
from project import mul


class Spectrum:
    def __init__(self, precision):
        self.precision = precision
        self.e = euler(1 << (2*precision).bit_length())
        self.actions = []
        for j in [1,2]:
            self.actions.append(sum(((self.e >> (2*i-j))&1)<<i for i in range(1,precision+1)))
        self.positive = [i for i in range(1,precision) if self.e>>i & 1]
        self.factors = []
        for n,c in coefficients((2*precision-1).bit_length()).items():
            for b in range(c.bit_length()):
                cost = (1<<b)-n
                if c>>b & 1 and 0 < cost < precision:
                    self.factors.append((cost,n))
        self.basis = {}

    def apply(self, row):
        # Extract the even coefficients of E(x)*row(x).
        value = 0
        while row:
            low = row & -row
            i = low.bit_length()-2
            value ^= self.actions[i&1] << (i//2)
            row ^= low
        return value

    def extend(self, degree):
        for i in range(1+len(self.basis),degree):
            val = 1<<i
            out = self.apply(val)
            while (out&-out) in self.basis:
                a,b = self.basis[out&-out]
                out ^= a
                val ^= b
            assert out&-out == 1<<i
            self.basis[out&-out] = out,val

    def lift(self,j,size):
        """Solve the left eigenvector in increasing order, normalized by f_j=1."""
        assert size+j-1 <= self.precision
        self.extend(j)
        mask = (1<<j)-1
        factors = [(cost,n,[]) for cost,n in self.factors if cost < size]
        sigma = 0
        f,product,scaled = [],[],[]
        for k in range(size):
            # Orders above j come from previous steps.
            row = 1<<j if k==0 else 0
            for d in range(1,k+1):
                row |= product[k-d] & (1<<(j+d))
            past = 0
            for d in range(1,k):
                if sigma>>d & 1:
                    past ^= f[k-d]
            row ^= past & ~((1<<(j+1))-1)
            # Delayed terms of the positive-cost factors.
            correction = 0
            for cost,n,history in factors:
                history.append(correction)
                for m in self.positive:
                    if m*cost>k:
                        break
                    correction ^= history[k-m*cost] << (m*n)
            target = 0
            for d in range(1,min(k+1,j)):
                target |= scaled[k-d] & (1<<(j-d))
            output = self.apply(row^correction) ^ target
            while output & mask:
                a,b = self.basis[output&-output]
                output ^= a
                row ^= b
            scalar = output>>j & 1
            sigma |= scalar<<k
            f.append(row)
            for _,_,history in factors:
                history[-1] ^= row
            product.append(output ^ target)
            scaled.append(row ^ past ^ (f[0] if k and scalar else 0))
        return sigma, f


def series_power(s,r,size):
    mask=(1<<size)-1
    answer = 1
    for digit in bin(r)[2:]:
        answer = mul(answer,answer,mask)
        if digit=='1':
            answer = mul(answer,s,mask)
    return answer


def section(poly):
    """Keep even exponents and halve them."""
    return sum(((poly >> (2*i)) & 1) << i for i in range((poly.bit_length()+1)//2))


def stream(sigma, j, precision):
    """Return bit n of the j-th stream for 1 <= n <= precision / a."""
    a = j & -j
    m = j // a
    power = 1 << (precision-1).bit_length()
    root = series_power(sigma, -pow(m,-1,power) % power, precision)
    theta = sum(1 << (1<<i) for i in range(precision.bit_length()))
    # A node with polynomial P asks for [v^(a*(n+1))] P * root^n.
    # Squaring doubles degrees, so both subsequences use this same root.
    def descend(poly, bound, base, stride):
        if not poly:
            return 0
        if bound == 0:
            return ((poly >> a) & 1) << base
        even = section((poly << a) & ((1 << (a*bound+2*a+1))-1))
        odd_bound = (bound-1)//2
        odd = section(mul(poly,root,(1 << (2*a*(odd_bound+1)+1))-1))
        return descend(even, bound//2, base, 2*stride) | descend(
            odd, odd_bound, base+stride, 2*stride)
    terms = descend(theta<<a, precision//a, 0, 1)
    for n in range(1,precision//(2*a)+1):
        assert terms >> n & 1 == terms >> (2*n) & 1
    return terms


def extract(streams,r,d):
    result = 1
    for j in range(1,1+(d-1)//r):
        a = j & -j
        bound = d
        while bound > r*j:
            result ^= streams[j] >> ((bound-r*j)//a) & 1
            if a == 1:
                break
            bound //= 2
    return result


def compute(size):
    first_r = 9
    max_index = (size-1)//first_r
    op = Spectrum(size)
    sigmas = [1]
    streams = [0]
    for j in range(1,max_index+1):
        precision = size - j*first_r
        sigma, _ = op.lift(j,precision)
        sigmas.append(sigma)
        streams.append(stream(sigma,j,precision))
    shift_tests = {}
    d = 1
    while 2*d <= max_index:
        mask = (1<<(2*d))-1
        count = 0
        for j in range(2*d,max_index+1):
            if size - j*first_r < 2*d:
                break
            base = sigmas[j-2*d]
            assert (sigmas[j]^base^(base<<d)) & mask == 0
            count += 1
        shift_tests[str(2*d)] = count
        d *= 2
    profiles = {}
    for k in range(4,size.bit_length()):
        d = 1<<k
        # Bit r is the parity B0 at this group size. Use only admissible odd r.
        classes = sum(extract(streams,r,d)<<r for r in range(first_r,d,2) if k<=r-2)
        profiles[str(d)] = hex(classes)
    return dict(first_r=first_r,size=size,shift_tests=shift_tests,
                streams=list(map(hex,streams[1:])),profiles=profiles)


if __name__ == "__main__":
    result = compute(1024)
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(result,output,indent=2)
            output.write("\n")
    assert result == json.loads(path.read_bytes())
    print(len(result["streams"]),result["shift_tests"])
