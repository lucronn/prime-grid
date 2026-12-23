"""Height and traffic checks for common rational functions of b/a."""
from hashlib import sha256
from itertools import combinations
from math import ceil, gcd, lcm, log2, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_monomial import YEAR, four, parameters
from grid_eisenstein_wheel import M, build
from grid_eisenstein_word import multiply, norm

LABEL_BITS = 332_192_806
SHARING = 1_028_988_264_776
YEAR_BITS = 8*320_000_000_000*YEAR


def run_experiment(positions, A, m):
    """A linear slope formula via remainders in Z[omega], checked at every prefix."""
    z = 3**m*A*A
    kappa = 2*z+1
    labels = [mpz(1+z*(z+1)*a*a//d) for a, b, d in positions]
    expected = prod(n for n in labels if fmpz(int(n)).is_prime())
    pi = mpz(1), mpz(0)
    for a, b, d in positions:
        step = mpz(z//d*a)
        pi = multiply(pi, (1+step*((a-b)//2), -step*b))
    modulus = norm(pi)
    assert modulus == prod(labels)
    conjugate = pi[0]-pi[1], -pi[1]
    coeff = [(2*kappa*a, 3*b-kappa*a) for a, b, d in positions]
    assert all(gcd(c,n) == 1 for (c,_),n in zip(coeff, labels))
    binary = bin(A*A*z*(z+1)//3)[2:]
    individual = [mpz(1)]*len(labels)
    point = mpz(1), mpz(0)
    widths = []
    for bit in binary:
        x, y = multiply(point, point)
        if bit == "1":
            x, y = 2*x, 2*y
        u, v = multiply((x,y), conjugate)
        q = (u+modulus//2)//modulus, (v+modulus//2)//modulus
        r, s = multiply(pi, q)
        point = x-r, y-s
        assert norm(point) < modulus
        u, v = point
        widths.append(max((kappa*(2*u-v)).bit_length(), (3*v).bit_length(), (2*kappa).bit_length()))
        for i, ((left, right), n) in enumerate(zip(coeff, labels)):
            current = individual[i]
            individual[i] = ((current*current) << (bit == "1")) % n
            assert (left*(u-individual[i])+right*v) % n == 0
    result = prod(gcd(n, x*x+x+1) for n,x in zip(labels, individual))
    assert result == expected
    print("Labels, prefixes, peak width, modulus bits, mean fraction, primes",
          len(labels), len(binary), max(widths), modulus.bit_length(),
          sum(widths)/len(widths)/modulus.bit_length(), sum(expected % n == 0 for n in labels))


def controls():
    for primes in ([7, 13], [7, 13, 19], [7, 13, 19, 31]):
        positions = [pos for r,s in combinations(primes,2) for pos in four(r,s)]
        A = lcm(*(i for i in range(5, 2*max(primes)+1, 2) if i % 3))
        assert all(A % a == A % d == 0 for a, b, d in positions)
        first = ceil((4*log2(A)+3)/log2(3))
        for m in (first, first+1, first+2):
            run_experiment(positions, A, m)


def exponent():
    _, A = parameters()
    factor, _, _ = build()
    z = mpz(3)**M * (factor*A*A)
    del factor
    assert (2*z+1).bit_length() == 166_096_422
    value = (z//3)*(z+1)*A**2
    del z
    bits = value.bit_length()
    assert bits == 332_571_022
    data = value.to_bytes((bits+7)//8, "little")
    del value
    assert sha256(data).hexdigest() == "8c6ac0704ccc3efc4fed15cdff2002c42c46a487aa80a85135ca1a6a3f0c4d8e"
    assert bytes(4) not in data and bytes([255])*4 not in data
    assert 3**50 > 2**79 and (M-1)//50*79 > 111_000_000
    assert bits < 3*111_000_000
    print("Common exponent bits, maximum run bound, bad prefixes bound",bits,38,117)
    return bits


def limits(bits, count):
    # Either all degrees in a block are low, or they are all high, or it switches.
    lower = count*LABEL_BITS-SHARING
    assert lower < 2**51 and count < 2**23
    global_limit = (lower-7)//6 - 24
    local_limit = (LABEL_BITS-3)//3 - 17*(count-1)-24
    cutoff = global_limit//(166_096_430+local_limit)
    low_price = global_limit-166_096_430*cutoff
    high_price = (cutoff+1)*local_limit
    assert 3*(2*(low_price+166_096_430*cutoff+23))+4 < lower
    assert 3*(local_limit+17*(count-1)+23)+2 < LABEL_BITS
    price = min(low_price,high_price)
    blocks = bits//52-117
    print("Labels, degree threshold, low coeff bits, high coeff bits",count,cutoff,low_price,local_limit)
    print("Uniform blocks, minimum bytes per block, years for fixed capacity, required mixed blocks",
          blocks,price//8,blocks*price/YEAR_BITS,blocks-YEAR_BITS//price)
    print("Years if capacity always above threshold",(bits//30-117)*high_price/YEAR_BITS)
    assert blocks*price > 2*YEAR_BITS


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    bits = exponent()
    for count in (4_941_823, 5_628_696):
        limits(bits,count)
    print("CPU seconds", process_time()-start)
