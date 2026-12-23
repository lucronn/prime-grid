"""A mirrored pair of square classes, explicit Euler products and a root gap."""
from math import gcd, isqrt, prod
from itertools import product
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_companion_powers import viewer_sieve
from grid_strip_holdout import small_primes
from grid_parallel_transfer import smooth_constant
from mersenne_grid_selection import GRID, LAST, WIDTH

BOUND = 2_000_000
M = 160_044_210
DEGREE = 500_000
HEIGHT = 8_000_000


def conic(primes):
    """Rational points giving both a Gaussian and a minus-73 representation."""
    smooth = bytearray([1])*(BOUND+1)
    for p in primes:
        if p > 65536:
            smooth[p::p] = bytes(BOUND//p)
    rows = []
    for k in range(1, 4097):
        for h in range((7*k+9)//10, 9*k//10+1):
            if gcd(h, k) != 1:
                continue
            a = 73*(h-k)**2-k*k
            b = 73*h*h-36*k*k
            c = 108*h*k-73*h*h-36*k*k
            if min(a, b, c) <= 0:
                continue
            common = gcd(a, b)
            assert c % common == 0
            a, b, c = a//common, b//common, c//common
            r = 6*a+b
            if b == 1 or r > BOUND or gcd(a*b, 6) > 1:
                continue
            if smooth[a] and smooth[b] and smooth[r]:
                assert gcd(r, a*b) == 1 and 0 < c < r
                assert 36*a*a+36*a*b+b*b == 73*c*c
                assert 24*a*b < r*r < (1 << 24)*a*b
                rows.append((a,b,c))
    assert len(rows) == len({((6*a+b)**2, a*b) for a,b,c in rows}) == 2803
    return sorted(rows)


def bounds(rows):
    L0 = smooth_constant()
    L = fmpz.primorial_ui(BOUND)//6 * L0
    assert L.bit_length() == 3_026_094
    for a,b,c in rows:
        r = 6*a+b
        assert L0 % (a*b) == L0 % r == 0
    # R^2 u^2 < N < R^2 (u^2+1) and min j > 24.
    lower = 2*(M*arb(2).log()+arb(12*24*L**2).log())/arb(10).log()
    upper = 2*(M*arb(2).log()+arb(12*2**24*L**2+1).log())/arb(10).log()
    assert lower > 99_999_999 and upper < 100_000_015
    print("Labels, example, decimal log bounds", len(rows), rows[0], float(lower), float(upper))
    assert (6*(2**27-1)+1)**2 < 2**60
    assert 144*(2**60)**2 < 2**128
    cost = 2*HEIGHT + 2*(DEGREE+1).bit_length() + 2**20 + 128*(DEGREE-1)
    floor = M//2 + L.bit_length()-1
    assert cost < floor
    assert 2*3_999_900 + (250000+1).bit_length()+1 < HEIGHT
    print("Uniform residual log upper bound, log2 T floor", cost, floor)


def characters(a):
    x = (0, 1, 0, -1)[a % 4]
    y = pow(a, 36, 73)
    if y == 72:
        y = -1
    return x, y, x*y


def local_ratio(primes):
    """Compute reciprocal L(1) values after removing all primes through BOUND."""
    ratio = arb(1)
    for i, conductor in enumerate((4, 73, 292)):
        value = -sum(characters(a)[i]*(arb(a)/conductor).digamma()
                     for a in range(1, conductor+1))/conductor
        assert value > 0
        ratio /= value
    table = [characters(i) for i in range(292)]
    for p in primes:
        a, b, c = table[p % 292]
        ratio *= arb(p**3)/((p-a)*(p-b)*(p-c))
    print("Euler product from L values", ratio)
    assert sum(abs(sum(t)) for i,t in enumerate(table) if gcd(i,292) == 1) == 216
    y = 49_999_999*arb(10).log()
    error = arb(216)/840*(1/y+arb(3)/(2*y*y)) + arb("1e-20")
    eps = error + (6+arb(64)/(3*(BOUND-4)))/BOUND
    lo = ratio*(-eps).exp()
    hi = ratio*(error+arb(2)/(BOUND-1)).exp()
    assert lo > arb("1.0000327") and hi < arb("1.0000368")
    print("Local ratio bounds", float(lo), float(hi))


def root_checks(rows):
    """Compare the splitting rule against direct evaluation on an entire scale period."""
    count = 0
    for a,b,c in rows[::101]:
        r, den = 6*a+b, a*b
        for q in small_primes(300):
            if (6*73*r*den*(6*a-b)*c) % q == 0:
                continue
            j = r*r*pow(den, -1, q) % q
            roots = [t for t in range(q) if (1+j*j*t*t*(1+144*t*t)) % q == 0]
            assert len(roots) == 1+sum(characters(q))
            for t in roots:
                x = (1+12*j*t*t)*den*pow(t*r*(6*a-b), -1, q) % q
                y = (1-12*j*t*t)*den*pow(t*r*c, -1, q) % q
                assert (x*x+1) % q == (y*y+73) % q == 0
            count += 1
    print("Complete local periods", count)


def pixel_test(rows):
    """Read four actual prime pixels, then test the center divisor on the full grid."""
    q, multiplier, offsets = 2_024_501, 42, (2609, 3721)
    a, b, c = 161113, 248929, 182833
    assert (a,b,c) in rows and fmpz(q).is_prime()
    center = multiplier*q
    positions = sorted(center+sign*t for t in offsets for sign in (-1,1))
    assert all(fmpz(n).is_prime() for n in positions)
    y, x = divmod(LAST-center, WIDTH)
    assert (x,y) == (17707,13788)
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    coords = source[source.index("function rawNumber("):source.index("function changeInNumber(")]
    line = source[source.index("function sieveRow("):source.index("let centerComposite=")]
    assert viewer_sieve(LAST, f"""
        const W={WIDTH}, C=(W-1)/2, X=C, both=true, downward=false;
        {coords}
        {line}
        const high=last-{y}*W;
        const row=primeProgression(high,W,1);
        for (const p of {positions}) {{
            const x=high-p, y={y};
            if (!row[x] || numberAt(x,y)!==p || numberAt(2*C-x,2*C-y)!==p)
                throw Error("prime or coordinate mismatched");
        }}
    """) == b""
    j = (6*a+b)**2 * pow(a*b,-1,q) % q
    assert len({n % q for n in positions}) == 4
    assert all((1+(j*n)**2*(1+144*n*n)) % q == 0 for n in positions)
    shared = gcd(*((a*b)**2+(6*a+b)**4*n*n*(1+144*n*n) for n in positions))
    assert shared == 2*q
    L0 = smooth_constant()
    L = L0*(fmpz.primorial_ui(BOUND)//6)
    lmod = int(L%q)
    T = pow(2, M//2, q)*lmod%q
    C = (T*T*(1+144*T*T))%q
    assert (T,C) == (779806,1047672)
    assert (1+C*j*j) % q
    challenge = pow(int(fmpz(-C).sqrtmod(q)), -1, q)
    residues = sorted((challenge, q-challenge))
    assert residues == [232134, 1792367]
    wheel = L0**2
    struck = sorted(d for r in residues for d in range(r, 2**33, q)
                     if d >= 289 and gcd(d,6) == 1 and wheel%d == 0)
    assert len(struck) == 680 and struck[0] == 2_256_635
    # Use the original N=1+RWw² formula for every modular check.
    R = pow(2,M,q)
    V = (1+R*(12*lmod)**2)%q
    for d in struck:
        assert (1+R*V*(lmod*d)**2) % q == 0
    print("Row primes, center prime divisor, smooth exclusions", positions, q, len(struck))


def small_primes_test(rows):
    # L=ab is enough to make T, Lj, and both displayed representations integral.
    hits = 0
    seen = set()
    for a,b,c in rows[::4]:
        L = a*b
        r = 6*a+b
        w = r*r
        u = 12*L*w
        m = max((u*u+1).bit_length(), (w*w).bit_length())
        m += (2-m) % 4
        R = 1 << m
        W = 1+R*(12*L)**2
        n = 1+R*W*w*w
        assert n not in seen and n % 24 == 17 and u*u+1 < R and w*w < R
        seen.add(n)
        assert n == (1+R*u)**2 + R*r*r*(6*a-b)**2
        assert n == (1-R*u)**2 + 73*R*r*r*c*c
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, n//2, n) == n-1)
        extra = (L*r*r)**2
        assert prime == (pow(3, W*extra << (m-1), n) == n-1)
        hits += prime
    assert len(seen) == 701 and hits == 9
    print("Reduced labels, prime hits", len(seen), hits)


def short_ratios():
    """A nonvacuous reduced check of all signs and the forbidden class."""
    T = 1 << 127
    for j in range(289, 8192, 2):
        if j % 3 and fmpz(1+(T*j)**2*(1+144*T*T)).is_prime():
            break
    else:
        raise AssertionError("Missing reduced prime")
    n = 1+(T*j)**2*(1+144*T*T)
    assert pow(2, n//2, n) == 1
    test = (1, 2, -1, -2, -j*(j-24), -j*(j+24), j*j-576)
    values = set()
    choices = (0,1,-1,j,-j,12*j,-12*j)
    for a,b,c in product(choices, choices, choices+(288*j,-288*j)):
        v = a+b*T+c*T*T
        if v:
            values.add(v)
    squares = {v*v % n for v in values}
    matches = {d for d in test if any(d*y % n in squares for y in squares)}
    assert matches == {test[0], *test[4:]}
    # Verify formal identities by exact polynomial division.
    X = fmpz_poly([0,1])
    F = 1+j*j*X**2+144*j*j*X**4
    for s in (1,-1):
        assert (1+s*12*j*X**2)**2+j*(j-s*24)*X**2 == F
    assert (j*(1+288*X**2))**2-(j*j-576) == 576*F
    print("Reduced j, prime bits, ratios, classes", j, n.bit_length(), len(values)**2, sorted(matches))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    begin = process_time()
    primes = tuple(small_primes(BOUND))
    rows = conic(primes)
    bounds(rows)
    local_ratio(primes)
    root_checks(rows)
    pixel_test(rows)
    short_ratios()
    small_primes_test(rows)
    print("CPU seconds", round(process_time()-begin, 4))
