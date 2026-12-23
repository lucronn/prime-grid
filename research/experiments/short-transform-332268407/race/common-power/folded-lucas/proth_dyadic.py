"""Extract both ends of the dyadic product signal, and test where the selector lives."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from time import perf_counter

from flint import arb, ctx, fmpq, fmpz, fmpz_mod_poly_ctx

from proth_rough import COUNT, square_indices
from proth_subfield import M, proth_mask
from proth_windows import TWO, FOUR, TARGET_ODD, numeric_control, raw_digits

K = M + TARGET_ODD.bit_length()
WIDTH = 1032


def odd_part(k, width):
    """Normalized product modulo 2^width, using only polynomials of degree < width."""
    modulus = 1 << width
    ring = fmpz_mod_poly_ctx(modulus)
    twice = ring([0, 2])
    poly = twice + 1
    unit = product = 1
    cutoff = min(k, max(2, (width+3)//3))
    for i in range(1, cutoff):
        ratio = int(poly(1))
        if i >= 2:
            assert (ratio-1) & (1-ratio) == 1 << (3*i-1)
        unit = (unit * ratio) % modulus
        product = (product * unit) % modulus
        assert i * poly.degree() < width
        poly = poly.compose(twice) * poly.compose(twice+1) * pow(ratio, -1, modulus)
    if k > cutoff:
        assert int(poly(1)) == 1
        product = product * pow(unit, k-cutoff, modulus) % modulus
    return product


def log_correction(k, split):
    """Enclose log2(F_k) - 2^(k+1), without constructing the giant leading term."""
    log2 = arb(2).log()
    correction = -arb(2) - arb(k*(k-1))/4 - k*arb.pi().log()/(2*log2)
    for j in range(min(split, k)):
        n = arb(1 << j)
        exact = (2*n+1).lgamma() - 2*(n+1).lgamma()
        correction += (exact + (arb.pi()*n).log()/2)/log2 - 2*n
    if k <= split:
        return correction

    # Sum each Stirling term over j >= split as a geometric progression.
    for s in range(1, 100):
        r = 2*s - 1
        ratio = arb(2)**(-r)
        coefficient = arb(fmpq.bernoulli(2*s)) / (2*s*r)
        geometric = (ratio**split - ratio**k) / (1-ratio)
        error = abs(coefficient) * (2+ratio) * geometric / log2
        if error < arb(2)**(-ctx.prec+100):
            return correction + arb(0, error)
        correction += coefficient * (ratio-2) * geometric / log2
    raise ArithmeticError("insufficient terms for requested precision")


def leading(correction, width):
    """Return exponent offset and mantissa including the high one bit."""
    offset = int(correction.floor().unique_fmpz())
    scaled = arb(2)**(correction-offset+width-1)
    head = int(scaled.floor().unique_fmpz())
    assert head.bit_length() == width
    return offset, head


def small_batches():
    cases = prime_count = witnesses = recoveries = 0
    for k in range(6, 18):
        top = 1 << k
        product = prod(int(fmpz.bin_uiui(1 << i, 1 << (i-1))) for i in range(1, k+1))
        # Independent telescoping factorial identity.
        denominator = prod(fmpz.fac_ui(1 << i) for i in range(1, k))
        assert product*denominator == fmpz.fac_ui(top)
        for width in (5, 11, 64, WIDTH):
            assert odd_part(k, width) == (product >> k) % (1 << width)
        assert product % (1 << (k+1)) == 1 << k
        bits = min(96, product.bit_length()-2)
        offset, head = leading(log_correction(k, 12), bits)
        assert offset+2*top == product.bit_length()-1
        assert head == product >> (product.bit_length()-bits)
        if k % 2:
            continue
        ell = 37
        assert product % ell == 0
        values = [v for v in range(1, 32, 6) if gcd(1+top*v, int(fmpz.fac_ui(31))) == 1]
        if not values:
            continue
        ns = [1+top*v for v in values]
        P = prod(ns)
        weighted = sum(v*(P//n) for n, v in zip(ns, values, strict=True))
        numerator = product**2 // ell * weighted
        signal = Fraction(numerator, P)
        for width in (5, 19, 64):
            modulus = 1 << width
            predicted = odd_part(k, width)**2 * pow(ell, -1, modulus)
            predicted *= sum(v*pow(n, -1, modulus) for n, v in zip(ns, values, strict=True))
            assert predicted % modulus == (signal.numerator >> (2*k)) * pow(
                signal.denominator, -1, modulus) % modulus
        answers = {}
        for plan in (TWO, FOUR):
            if len(ns) <= plan.degree:
                answers[plan.degree] = numeric_control(numerator, P, k, 1, 5, values, plan)[0]
        truth = []
        for n, v in zip(ns, values, strict=True):
            actual = bool(fmpz(n).is_prime())
            assert actual == (pow(3, (n-1)//2, n) == n-1)
            if actual:
                truth.append(v)
                assert n > top and gcd(n, product) == 1
            else:
                assert product % n == 0
                for q, e in fmpz(n).factor():
                    for j in range(1, e+1):
                        t = int(q**j)
                        i = (t-1).bit_length()
                        assert i <= k and (1 << (i-1)) < t <= 1 << i
                        assert int(fmpz.bin_uiui(1 << i, 1 << (i-1))) % int(q) == 0
                        witnesses += 1
        assert signal.denominator == prod(1+top*v for v in truth)
        assert all(result == truth for result in answers.values())
        prime_count += len(truth)
        recoveries += len(answers)
        cases += len(values)
    print("small inputs, primes, prime power witnesses, recoveries", cases, prime_count,
          witnesses, recoveries)
    assert min(prime_count, witnesses, recoveries) > 0


def ambiguity():
    """Keep both ends of the numerator fixed, and vary the true fractional part."""
    k, ell = 16, 37
    ns = [1+(v << k) for v in (1, 7, 13)]
    P = prod(ns)
    D = prod(n for n in ns if fmpz(n).is_prime())
    C = P//D
    assert D > 2 and gcd(C, D) == 1
    base = prod(int(fmpz.bin_uiui(1 << i, 1 << (i-1))) for i in range(1, k+1))
    F = base**2 // ell
    multiplier = sum(v*(P//n) for v, n in zip((1, 7, 13), ns, strict=True))
    low = 1 << (2*k+WIDTH)
    head = F.bit_length() - WIDTH
    seen = set()
    for h in (1, D-1):
        residue = h*pow(multiplier, -1, D) % D
        adjustment = (residue - F//C) * pow(low, -1, D) % D
        alternate = F + adjustment * C * low
        assert alternate >> head == F >> head and alternate % low == F % low
        assert gcd(alternate, P) == C
        assert (alternate*multiplier) % P == h*C
        seen.add(tuple(raw_digits(alternate * multiplier, P, k, 0, TWO)))
    assert len(seen) == 2


def population_sum():
    mask = proth_mask()
    for j in square_indices():
        mask[j//8] &= ~(1 << (j % 8))
    weights = [sum(1+6*b for b in range(8) if x >> b & 1) for x in range(256)]
    total = count = 0
    for index, byte in enumerate(mask):
        if byte:
            count += byte.bit_count()
            total += 48*index*byte.bit_count() + weights[byte]
    assert count == COUNT and total < 1 << 53
    return total


def target():
    total = population_sum()
    assert K == 332_192_808 and WIDTH < M
    assert total == 3_019_920_507_494_544
    print("positions and multiplier sum", COUNT, total)
    start = perf_counter()
    unit = odd_part(K, WIDTH)
    assert odd_part(K, WIDTH+16) % (1 << WIDTH) == unit
    correction = log_correction(K, 32)
    independent = log_correction(K, 48)
    assert correction.overlaps(independent)
    for plan, ell in ((TWO, (1 << 219)+185), (FOUR, (1 << 447)+99)):
        assert (1 << plan.lower) <= ell < (1 << plan.upper) and fmpz(ell).is_prime()
        # Each B*v/(1+B*v) is between 1-1/B and 1.
        adjust = (arb(COUNT)/(TARGET_ODD*ell)).log()/arb(2).log() - M
        adjust += arb(0, arb(2)**(-M+2))
        offset, head = leading(2*correction + adjust, WIDTH)
        assert (offset, head) == leading(2*independent + adjust, WIDTH)
        low = unit**2 * total * pow(ell, -1, 1 << WIDTH) % (1 << WIDTH)
        digest = sha256(b"".join(x.to_bytes(WIDTH//8, "big") for x in (head, low)))
        expected = {
            2: "7cf0afc3779cb37fce6c2ea5ac4ddacfccaa42d9f9d4b3e34c4f19d3bea3d355",
            4: "c6e7c2271182bb087916517c8e40f9556165cf5c69f5bf075f76eaf508532fff",
        }
        assert digest.hexdigest() == expected[plan.degree]
        print("degree, exponent offset, head/low 64-bit ends, sha256", plan.degree, offset,
              f"{head >> (WIDTH-64):016x}", f"{low % 2**64:016x}", digest.hexdigest())
    print("endpoint calculations incl. repeat checks, seconds", perf_counter()-start)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    ctx.prec = WIDTH + 224
    small_batches()
    ambiguity()
    target()
