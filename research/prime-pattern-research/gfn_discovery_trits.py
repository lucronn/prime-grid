"""Ternary GFN proof steps, a deterministic cubic guard and a block scale reset."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from random import Random

from flint import arb, ctx, fmpz
from gmpy2 import digits as base_string

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_grid import LOW, PRIMES
from gfn_discovery_parity_kernel import plan as first
from gfn_dither import center, nearest, shift, square, value


N = 1 << 20
HEIGHT = 332_825_253
TAIL = 1_093_926_913
LEFT = PRIMES[11:32]+(TAIL,)
RIGHT = PRIMES[:11]
S, T = prod(LEFT), prod(RIGHT)
Q = S*T
COFACTORS = [S//p for p in LEFT]
WEIGHTS = [T//p for p in RIGHT]
L = 1 << 24
PAD = F(1, 2)+F(1, 1 << 15)
BLOCK = 8192


def bounds():
    with ctx.workprec(448):
        upper = int((arb(2)**(arb(HEIGHT)/N)).ceil().unique_fmpz())
        assert N*arb(upper-1).log() < HEIGHT*arb(2).log() < N*arb(upper).log()
    lower = LOW**2
    assert len(set(LEFT+RIGHT)) == 33 and gcd(Q, 3) == 1
    assert all(fmpz(p).is_prime() and (p-1) % (N//2) == 0 for p in PRIMES[:33])
    assert fmpz(TAIL).is_prime() and (TAIL-1) % (N//2) == N//4
    radius = N*N//2 * (upper*PAD)**3
    # The all-half residue forces this much raw range even after integral recoding.
    floor = N*(lower//2-1)**3
    assert 2*floor > 3*max(LEFT+RIGHT)**32
    print("Recoding floor / largest possible 32-field product", floor/max(LEFT+RIGHT)**32)
    assert 2*radius < 3*Q
    assert upper*PAD < T//2 and all(p % 16 == 1 for p in RIGHT)
    # The deterministic envelope also distinguishes the two 33-field choices.
    old = prod(PRIMES[:33])
    assert N*N//2 * ((upper-1)//2)**3 > 3*old//2

    limit = radius/Q+F(len(LEFT)*(upper+1), 2*T)
    mass = sum(p//2 for p in RIGHT)
    mu_min, mu_max = F(T, upper), F(9*T, lower)
    approx = 1+F(mass, 2*L)+F(mass, 2*L**2)
    top = mu_max*F(len(RIGHT), 2)+approx
    lift_error = approx/mu_min+top/(2*L**2)
    assert limit+lift_error < F(3, 2)
    level = int(limit+F(len(RIGHT), 2))
    assert level == 6
    error = F(mass, 2*L**2)+F(level, 2*L)
    carry = int(mu_max*limit)+2
    assert error+F(carry, lower) < PAD-F(1, 2)
    assert (mass//2+L)*L < 2**63 and top*L < 2**63
    assert top*(L**2/mu_min+1) < 2**63
    assert level*(mu_max+1)+carry < 2**31
    print("Bounds B, Q/B^3, min/max T/B", upper, Q/upper**3, T/upper, T/lower)
    print("Cube/Q, d/T, lift error, margin, projection error, carry",
          *(float(x) for x in (radius/Q, limit, lift_error, F(3, 2)-limit-lift_error, error)), carry)
    return upper


def convolve(x, y):
    n = len(x)
    out = [0]*n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i+j) % n] += a*b if i+j < n else -a*b
    return out


def check_extrema():
    cases = 0
    for n in (2, 4):
        for x, y, z in product(product((-1, 1), repeat=n), repeat=3):
            result = convolve(convolve(x, y), z)
            assert 2*max(map(abs, result)) <= n*n
            cases += 1
    for n in (2, 4, 8, 16, 32, 64):
        ones = [1]*n
        assert convolve(square(ones), ones)[n//2-1] == -n*n//2
    # For n=2m the two halves of the all-one square have slopes two.
    # At m-1 the cube subtracts the upper half from the lower half.
    m = N//2
    assert m*(m+1)-N*m-m*(m+1) == -N*N//2
    print("Exhausted sign triples and full-length extremum", cases, -N*N//2)


def recover(cube, base):
    """Solve (B-J)k=c modulo the first bank, using the negative seam."""
    modulus = base**len(cube)+1
    last = 0
    for coefficient in reversed(cube):
        last = base*last+coefficient
    k = [0]*len(cube)
    for p, scale in zip(LEFT, COFACTORS, strict=True):
        u = last*pow(modulus*scale, -1, p) % p
        inverse = pow(scale, -1, p)
        for i in reversed(range(len(cube))):
            k[i] += scale*center(u, p)
            u = (base*u-cube[i]*inverse) % p
        assert (u+k[-1]*inverse) % p == 0
    assert all(abs(r) <= 11*S for r in k)
    return k


def project(row, tag, base, multiplier):
    """Use just a high signed dot to locate the lift and both dots for the carry."""
    scale = multiplier*T
    weights = [nearest(scale*L**2, base*p) for p in RIGHT]
    hi = [nearest(w, L) for w in weights]
    lo = [w-L*h for w, h in zip(weights, hi, strict=True)]
    high = sum(x*h for x, h in zip(row, hi, strict=True))
    low = sum(x*l for x, l in zip(row, lo, strict=True))
    approx = (high//L)*nearest(L**2*base, scale)
    assert max(abs(high), abs(low)+L**2//2, abs(approx)) < 1 << 63
    level = tag+3*nearest(-approx-tag*L**2, 3*L**2)
    whole = nearest(scale, base)
    frac = nearest((scale-base*whole)*L, base)
    h = level*whole+(high+(low+L**2//2)//L+level*frac)//L
    return level, h


def check_exit(row, level, multiplier, base, carry, previous, expected):
    """Try emitting T first and use only a four-bit correction in the S rows."""
    delta = previous-base*carry
    words = [center(multiplier*v+delta*pow(weight, -1, q), q)
             for v, weight, q in zip(row, WEIGHTS, RIGHT, strict=True)]
    low = multiplier*(sum(row)+level)+delta-sum(words)
    correction = center(low, 16)
    assert abs(correction) <= 5
    decoded = sum(w*t for w, t in zip(words, WEIGHTS, strict=True))+correction*T
    assert decoded == expected
    assert all(decoded % q == expected % q and (decoded+T) % q != expected % q
               for q in LEFT)
    return correction


def step(digits, base, multiplier, counts):
    n = len(digits)
    cube = convolve(square(digits), digits)
    assert 2*max(map(abs, cube)) <= n*n*max(map(abs, digits))**3
    diagonal = [0]*n
    for i, x in enumerate(digits):
        wraps, j = divmod(3*i, n)
        diagonal[j] = (-x if wraps & 1 else x) % 3
    assert diagonal == [c % 3 for c in cube]
    k = recover(cube, base)
    d, h, tags, lifts = [], [], [], []
    for c, low, r, prev in zip(cube, diagonal, k, shift(k), strict=True):
        term = base*r-prev
        # Recover the twelve quantities from the second bank and diagonal.
        row = [center((c-term)*pow(S*weight, -1, p), p)
               for weight, p in zip(WEIGHTS, RIGHT, strict=True)]
        linear = sum(x*w for x, w in zip(row, WEIGHTS, strict=True))
        tag = (low-term)*pow(S, -1, 3) % 3
        residue = (tag-linear)*pow(T, -1, 3) % 3
        level, carry = project(row, residue, base, multiplier)
        actual = linear+level*T
        assert abs(level) <= 6 and actual*S == c-term
        assert abs(multiplier*actual-base*carry) <= base*(PAD-F(150_000, base))
        wrong, _ = project(row, (residue+1) % 3, base, multiplier)
        assert (linear+wrong*T)*S != c-term
        d.append(actual)
        h.append(carry)
        tags.append(tag)
        lifts.append((row, level))
    output = [multiplier*w-base*a+b for w, a, b in zip(d, h, shift(h), strict=True)]
    assert max(map(abs, output)) <= PAD*base
    for (row, level), a, b, expected in zip(lifts, h, shift(h), output, strict=True):
        correction = check_exit(row, level, multiplier, base, a, b, expected)
        counts["nonzero exit corrections"] += correction != 0
    assert [x % 3 for x in output] == [
        (multiplier*t-base*a+b) % 3 for t, a, b in zip(tags, h, shift(h), strict=True)]
    assert (S*value(output, base)-multiplier*value(digits, base)**3) % (base**n+1) == 0
    if h[-1]:
        damaged = output.copy()
        damaged[0] += 2*h[-1]
        assert value(damaged, base) != value(output, base)
        counts["signed seam detected"] += 1
    counts["lifts and tag faults"] += n
    counts["steps"] += 1
    return output


def encode(x, base, n):
    """Centered digits, returning the last carry across X^n=-1."""
    row = []
    for _ in range(n):
        digit = center(x, base)
        row.append(digit)
        x = (x-digit)//base
    row[0] -= x
    assert max(map(abs, row)) <= base//2+1
    return row


def replay(base, n, exponent, width, counts):
    modulus = base**n+1
    trits = base_string(exponent, 3)
    lead = (len(trits)-1) % width+1
    prefix = int(trits[:lead], 3)
    correct = pow(S, (3**width-1)//2, modulus)
    x = pow(3, prefix, modulus)
    for start in range(lead, len(trits), width):
        row = encode(x, base, n)
        for offset, b in enumerate(trits[start:start+width]):
            if offset == width-1:
                alternate = (int(b)+1) % 3
                damaged = step(row, base, 3**alternate, Counter())
                faulty = value(damaged, base)*correct % modulus
                assert faulty == pow(3, 3*prefix+alternate, modulus)
            row = step(row, base, 3**int(b), counts)
            prefix = 3*prefix+int(b)
        y = value(row, base)
        x = y*correct % modulus
        assert x == pow(3, prefix, modulus)
        counts["changed last trit detected"] += x != faulty
        counts["omitted reset detected"] += x != y
        counts["blocks"] += 1
    assert prefix == exponent
    return x


def edge_cases(upper):
    """A single coefficient at the deterministic guard, including an actual alias."""
    base = upper-1
    failures = 0
    for sign, multiplier in product((-1, 1), (1, 3, 9)):
        c = sign*(N*N//2)*(base//2)**3
        exact = nearest(c, S)
        row = [center(exact*pow(weight, -1, q), q)
               for q, weight in zip(RIGHT, WEIGHTS, strict=True)]
        partial = sum(x*w for x, w in zip(row, WEIGHTS, strict=True))
        assert (exact-partial) % T == 0
        tag = ((exact-partial)//T) % 3
        lift, h = project(row, tag, base, multiplier)
        assert exact == partial+lift*T and abs(multiplier*exact-h*base) <= base*PAD
        failures += (partial-T*nearest(partial, T)) != exact
    assert failures == 6
    print("Synthetic edge aliases with the diagonal omitted", failures)
    # Eight near-half fractions give equal low three bits for opposite corrections.
    for sign in (-1, 1):
        row = [sign*(q//2) if i < 8 else 0 for i, q in enumerate(RIGHT)]
        expected = -sign*(sum(WEIGHTS[:8])//2)
        assert abs(expected) < LOW**2//2
        correction = check_exit(row, -4*sign, 1, base, 0, 0, expected)
        assert correction == -4*sign and correction % 8 == 4
    print("Low three-bit collision at exit corrections -4 and +4")


def physical_heads():
    cases = [(first(), 11**11, 332_504_890), (second(), 269**5, 332_716_829)]
    for plan, extra, bits in cases:
        base = plan.radix**2
        assert all(pow(base, N, q) != q-1 for q in LEFT)
        with ctx.workprec(384):
            log = N*arb(base).log()-arb(2*plan.s**2*extra).log()
            length = int((log/arb(2).log()).floor().unique_fmpz())
            assert length == bits
            trits = int((log/arb(3).log()).floor().unique_fmpz())
            head = int((log-(trits-80)*arb(3).log()).exp().floor().unique_fmpz())
        # Independent directed integer enclosure with a common power of three.
        lo = hi = base
        dropped = 0
        for _ in range(20):
            lo, hi = lo*lo, hi*hi
            trim = max(0, len(base_string(hi, 3))-512)
            unit = 3**trim
            lo, hi = lo//unit, -(-hi//unit)
            dropped = 2*dropped+trim
        denominator = 2*plan.s**2*extra*3**(trits-80-dropped)
        assert lo//denominator == hi//denominator == head
        full, rest = divmod(trits, BLOCK)
        # Integer operation counts for the binary prefix and a cached reset.
        prefix_bound = (3**(rest+1)-1).bit_length()-1
        power = (3**BLOCK-1)//2
        prep_squares = power.bit_length()-1
        prep_products = power.bit_count()-1
        print("d, binary steps, ternary steps, full blocks, prefix square cap, reset preparation",
              plan.d, bits, trits, full, prefix_bound, prep_squares, prep_products)
        yield base, head


def check_chain(upper):
    rng = Random(20261222611)
    counts = Counter()
    for base, head in physical_heads():
        assert LOW**2 <= base <= upper
        for n in (2, 4, 8, 16):
            for multiplier in (1, 3, 9):
                for x in ([base//2]*n, [(-1)**i*(base//2) for i in range(n)],
                          [rng.randint(-base//2, base//2) for _ in range(n)]):
                    step(x, base, multiplier, counts)
            replay(base, n, head, 7, counts)
    assert counts["blocks"] == counts["omitted reset detected"] == 88
    assert counts["changed last trit detected"] == counts["blocks"]
    assert counts["signed seam detected"] > 0
    print("Connected scaled carry", dict(counts))


def small_certificates():
    """Check the trit block rule through the order proof on short actual integers."""
    counts = Counter()
    for radix in range(2, 129, 2):
        if not radix % 3:
            continue
        odd = radix//(radix & -radix)
        sides = [p for p in range(3, odd+1, 2) if odd % p == 0 and fmpz(p).is_prime()]
        for n in (2, 4, 8):
            p = radix**(2*n)+1
            assert gcd(p, S) == 1
            w = odd**2
            exponent = (p-1)//(2*w)
            trits = base_string(exponent, 3)
            x = 1
            for j in range(0, len(trits), 4):
                block = trits[j:j+4]
                for b in block:
                    x = pow(x, 3, p)*3**int(b)*pow(S, -1, p) % p
                x = x*pow(S, (3**len(block)-1)//2, p) % p
            assert x == pow(3, exponent, p)
            sign = pow(x, w, p)
            assert sign == pow(3, (p-1)//2, p)
            certified = sign == p-1
            for r in sides:
                check = pow(x, 2*w//r, p)
                assert check == pow(3, (p-1)//r, p)
                certified &= gcd(check-1, p) == 1
            prime = bool(fmpz(p).is_prime())
            assert not certified or prime
            assert not prime or sign == p-1
            counts["primes" if prime else "composites"] += 1
            counts["full-order passes"] += int(certified)
    print("Small candidate checks", dict(counts))


def main():
    upper = bounds()
    check_extrema()
    edge_cases(upper)
    check_chain(upper)
    small_certificates()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all proof and trajectory checks")
    main()
