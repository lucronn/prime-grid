"""A trit of a reduced denominator detects any number of prime coordinates."""
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, num_digits

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import four
from grid_eisenstein_wheel import M, build


def trits(value):
    """Least t with value < 3**t. GMP may overestimate by one digit."""
    estimate = int(num_digits(mpz(value),3))
    power = mpz(3)**(estimate-1)
    if power > value:
        estimate -= 1
        power //= 3
    assert power <= value < 3*power
    return estimate


def angular_mass(split, x, y):
    """Return J and J times the first coefficient, combining disjoint prime sets."""
    rows = [(int(q),2*(int(u)**2-3*int(v)**2),0) for q,u,v in zip(split,x,y)]
    while len(rows) > 1:
        combined = []
        for i in range(1,len(rows),2):
            a,s,p = rows[i-1]
            b,t,q = rows[i]
            # s/a and t/b are trace sums. p/a, q/b are pair-product sums.
            combined.append((a*b, s*b+t*a, p*b+q*a+s*t))
        if len(rows) % 2:
            combined.append(rows[-1])
        rows = combined
    j,_,pairs = rows[0]
    return j, 8*comb(len(split),2)*j-pairs


def denominator(power, product, u):
    """Reduced denominator of product/B with B = 1 mod u²."""
    v = (product-1)//u
    b = 1 + u*u*((power*(power+1)*v*v) % product)
    assert b % product == (power*power+power+1) % product
    assert b % (u*u) == 1
    return b//gcd(product,b)


def read(den, u, t, j, k, scale):
    flag = int(den//(u*3**t)%3)
    mass = -(int((den-1)//u % scale))*pow(int((k//j) % scale),-1,scale) % scale
    return flag,mass


def controls():
    split = [7,13,19]
    coords = [pt for r,s in combinations(split,2) for pt in four(r,s)]
    j = prod(split)
    a0 = lcm(*(i for i in range(1,39) if gcd(i,6)==1))
    u = 3**144
    scale = 3**trits(4*len(coords)*j)
    tests = 0
    counts = {}
    for multiplier in (1,19,311):
        k = a0*a0*multiplier
        z = u*k
        assert u > 64*k*k
        e = a0*a0*z*(z+1)//3
        t = trits(4*len(coords)*k)
        assert t < 144 and k % j == 0
        labels = [1+z*(z+1)*a*a//d for a,b,d in coords]
        primality = [bool(fmpz(n).is_prime()) for n in labels]
        all_power = pow(mpz(2),e,prod(mpz(n) for n in labels))
        # Exercise every subset by reducing the common power once per subset.
        for mask in range(1<<len(labels)):
            chosen = [i for i in range(len(labels)) if mask >> i & 1]
            product = prod(mpz(labels[i]) for i in chosen)
            hits = [i for i in chosen if primality[i]]
            mass = sum(j*coords[i][0]**2//coords[i][2] for i in hits)
            power = all_power % product
            first = denominator(power,product,u)
            assert read(first,u,t,j,k,scale) == (2*bool(hits),mass)
            other = denominator(pow(power,3,product),product,u)
            assert read(other,u,t,j,k,scale) == (0,0)
            counts[len(hits)] = counts.get(len(hits),0)+1
            tests += 1
    assert tests == 12288 and max(counts) >= 2
    print("Reduced subsets by prime count",counts)


def full_grid():
    a,split,x,y,_ = parameters()
    extra,_,_ = build()
    k = a*a*extra
    count = 4*comb(len(split),2)
    start = process_time()
    j,mass = angular_mass(split,x,y)
    print("CPU for all-coordinate coefficient",process_time()-start)
    digest = sha256(mass.to_bytes((mass.bit_length()+7)//8,"big")).hexdigest()
    assert digest == "15c8925d18cb7a119395c12c7fb21ff1e42ca8c5ee576026e4f4c3935e631a0c"
    assert mass % 1_000_000_007 == 937_776_304 and gcd(mass,j) == 193
    assert k % j == 0 and (k//j) % 3 != 0
    t = trits(4*count*k)
    p = trits(4*count*j)
    assert p <= t < M
    print("Count, J bits, all-coordinate mass bits, hash",count,j.bit_length(),mass.bit_length(),digest)
    print("Presence trit, t, exact mass trits, bits",M+t,t,p,(3**p).bit_length())
    # High ternary block of the denominator after cancellation of a known subset.
    u = mpz(3)**M
    scale = 3**p
    for example in (0, j//91, mass, 4*count*j-1):
        s = (k//j)*example
        block = (-s) % u
        assert int(block//(mpz(3)**t) % 3) == 2*bool(example)
        assert (-int(block % scale)*pow(int((k//j)%scale),-1,scale)) % scale == example
    print("Full scale endpoint checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    full_grid()
    print("CPU seconds",process_time()-start)
