"""Bounds in a shared-character model and calibration on the existing 16–32M sieve."""
from hashlib import sha256
from math import cos, isqrt, pi, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpq, fmpq_poly
import numpy as np

from grid_parallel_sqlines import DENSE_DIGEST, pixels, replay
from grid_parallel_sqperiod import MAX_HITS, TRIAL
from grid_parallel_sqprimitive import HEIGHT, LAST
from grid_strip_holdout import small_primes

COUNT = 7_146_230
CUTOFF = 80_000_000_000_000
MID = TRIAL//2


def max_divisors(limit):
    """A maximizing exponent vector on consecutive primes is nonincreasing."""
    primes = list(small_primes(100))

    def visit(value, count, index, maximum):
        best = (count, value)
        for e in range(1, maximum+1):
            value *= primes[index]
            if value > limit:
                break
            best = max(best, visit(value, count*(e+1), index+1, e))
        return best

    return visit(1, 1, 0, limit.bit_length())


def low_prime_powers():
    """Sum 4/(j p^j) over p^j = 1 mod 12 through the old trial cutoff."""
    small = list(small_primes(isqrt(TRIAL)))
    flags = np.ones((TRIAL-1)//12+1, dtype=bool)
    flags[0] = False
    for p in small[2:]:
        j = (-pow(12, -1, p)) % p
        if 1+12*j == p:
            j += p
        flags[j::p] = False
    split = (1+12*np.flatnonzero(flags)).tolist()
    assert len(split) == 493_135
    total = sum(4/arb(p) for p in split)
    for p in small[2:]:
        power = p*p
        j = 2
        while power <= TRIAL:
            if power % 12 == 1:
                total += 4/arb(j*power)
            j += 1
            power *= p
    return total


def moment(s):
    """Logarithm of the product of the four Dirichlet L-functions modulo 12."""
    a, b, c, d = [s.zeta(arb(r)/12) for r in (1, 5, 7, 11)]
    return ((a+b+c+d).log()+(a+b-c-d).log()+(a-b+c-d).log()
            +(a-b-c+d).log()-4*s*arb(12).log())


def majorant():
    """Exact Hermite interpolation with a single transition at 1/2."""
    x = fmpq_poly([0, 1])
    nodes = [round(4096*(1-cos(pi*j/60))) for j in range(1, 30)]
    assert nodes == sorted(set(nodes)) and 0 < min(nodes) < max(nodes) < 4096
    left = x*prod((x-fmpq(t, 8192))**2 for t in nodes)
    right = (x-1)*(x-fmpq(1, 2))*prod((x-1+fmpq(t, 8192))**2 for t in nodes)
    gcd, u, v = left.xgcd(right)
    assert gcd == 1
    poly = left*u
    assert poly.degree() == 118 and poly[0] == 0 and poly+right*v == 1
    return poly


def bounds():
    limit = (2*HEIGHT+1)*(2*LAST+1)
    divisors, witness = max_divisors(limit)
    assert (divisors, witness) == (46080, 17328426347232000)
    poly = majorant()
    alpha = arb(2).log()/arb(CUTOFF).log()
    total = sum(arb(poly[j])*moment(1+alpha*j) for j in range(1, poly.degree()+1))
    partial = (total-low_prime_powers())*(1+1/arb(TRIAL))
    tail = 2*arb(COUNT-1)*divisors/((CUTOFF-1)//4)
    mu = arb("0.688")
    assert 0 < partial < arb("0.655") and tail < arb("0.033") and partial+tail < mu
    print("Determinant limit, maximum divisor count, partial, tail, sum",
          limit, divisors, float(partial), float(tail), float(partial+tail))
    rho = 1-(-mu/(1-4/arb(TRIAL))).exp()
    assert rho < arb("0.49742")
    assert COUNT*(1-rho) > 3_591_553
    print("Removal upper, expected survivors lower", float(rho), float(COUNT*(1-rho)))
    for gain, ceiling in ((arb("2.5"), "0.00029"), (arb(110000), "1.2e-73")):
        delta = 1-1/gain-rho
        rate = (mu+delta)*(1+delta/mu).log()-delta
        bound = (-COUNT*rate/MAX_HITS).exp()
        assert delta > 0 and bound < arb(ceiling)
        print("Gain, conditional model tail bound", float(gain), float(bound))


def pair_controls():
    """Exhaust the true parity cosets in the synthetic model on small fields."""
    from math import gcd
    pairs = [(2*r+1, 2*v+1) for r in range(1, 9) for v in range(8)
             if (r+v) % 2 and gcd(2*r+1, 2*v+1) == 1]
    checks = 0
    for p in small_primes(200):
        if p % 12 != 1:
            continue
        h = (p-1)//4
        matrix = []
        for a, b in pairs:
            row = [(a*x+b*y) % (2*h) == h for x in range(0, 4*h, 2)
                   for y in range(h % 2, 4*h, 2)]
            assert sum(row) == 4*h
            matrix.append(row)
        data = np.array(matrix, dtype=np.int64)
        joint = data @ data.T
        for i, (a, b) in enumerate(pairs):
            for j, (c, d) in enumerate(pairs[:i]):
                assert joint[i, j] == 4*gcd(h, abs(a*d-b*c))
                checks += 1
    print("Exact parity-model pair checks", checks)


def compile_probe(folder):
    """Reuse the numerical grid code. Keep the 16M membership fixed during each pass."""
    source = Path(__file__).with_name("grid_parallel_sqlines.cpp").read_text()
    source = source[:source.index("int main(")]
    replacements = [
        ("struct Plane {", "U two = 2, three = 3;\nstd::vector<int> group;\nstruct Plane {"),
        ("81*power(16,-1,p)%p", "power(three,4,p)*power(two,-4,p)%p"),
        ("power(256,-1,p)", "power(two,-8,p)"),
        ("(p-power(36,-1,p))*power(2,-4*height,p)%p",
         "(p-power(three,-2,p))*power(two,-4*height-2,p)%p"),
        ("if (!entry) {", "if (!(entry & 3)) {\n        group.push_back(&entry-mask.data());"),
        ("36*power(3,4*r,p)%p*power(2,4*v,p)%p",
         "power(three,4*r+2,p)*power(two,4*v+2,p)%p"),
        ("entry |= 2;", "entry |= 4;"),
    ]
    for old, new in replacements:
        assert source.count(old) == 1
        source = source.replace(old, new)
    driver = Path(__file__).with_suffix(".cpp").read_text()
    unit = folder/"incidence.cpp"
    unit.write_text(source+driver)
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
         unit, "-o", folder/"incidence"], check=True)


def observed():
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        replay(folder, MID)
        old = folder/f"mask{MID}"
        compile_probe(folder)
        trial = pixels(TRIAL)
        fresh = trial[trial > MID]
        assert len(fresh) == 235583
        fresh.tofile(folder/"interval")
        probabilities = 4/(fresh.astype(float)-1)
        print("Expected incidences and distinct hits", 7_450_408*probabilities.sum(),
              7_450_408*(-np.expm1(np.log1p(-probabilities).sum())))
        for seed in (0, 576183):
            run(["rtk", "proxy", folder/"incidence", old, folder/"interval",
                 folder/"final", str(seed)], check=True)
            if seed == 0:
                digest = sha256((folder/"final").read_bytes()).hexdigest()
                assert digest == DENSE_DIGEST


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.threads = 1
    ctx.prec = 512
    start = process_time()
    bounds()
    pair_controls()
    print("Bounds and parity checks CPU seconds", round(process_time()-start, 3))
    observed()
