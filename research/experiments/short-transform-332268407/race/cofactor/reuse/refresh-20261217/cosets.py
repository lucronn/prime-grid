"""Word and carry compatibility when part of a removed Mersenne product is hidden."""

from decimal import Decimal, localcontext
from math import gcd, prod

from flint import ctx, fmpz

from catalogue import catalogue, require


def indices(p, primes):
    """Indices for the strongest local cosets in the note, with small arithmetic."""
    result = {}
    for f in primes:
        k, rest = divmod(f-1, 2*p)
        require(rest == 0 and pow(2, p, f) == 1, "unexpected local order")
        result[f] = 2*p*gcd(k, pow(2, p, k)-2)
    return result


def margin(removed, index, width):
    """Ratio of the lower main term to the Fourier error for every word/carry."""
    n = prod(index)
    require(removed % n == 0, "bad radical")
    with localcontext() as context:
        context.prec = 60
        count = removed//(9 << width)
        main = Decimal(count)*prod((f-1)//d for f, d in index.items())/n
        error = Decimal(n).sqrt()*(1+Decimal(n).ln())
        for f, d in index.items():
            error *= 1 + 1/(d*Decimal(f).sqrt())
        return main/error


def exhaustive():
    """Compare actual powers of all permitted bases with the coset description."""
    p, q, factors = 29, 2089, (233, 1103)
    m = (1 << p)-1
    r = prod(factors)
    require(m == q*r, "control product")
    actual = pow(3, m-1, m)
    direct = {pow(3*pow(z, 2*p, m), m-1, m)
              for z in range(1, m, q) if gcd(z, r) == 1}
    index = indices(p, factors)
    tests = [((f-1)//d, f, pow(actual, (f-1)//d, f)) for f, d in index.items()]
    projected = {a for a in range(actual % q, m, q)
                 if all(pow(a, order, f) == target for order, f, target in tests)}
    require(projected == direct and len(direct) == 38, "local cosets differ")
    # Here the available coset is too small to cover all 72 cells.
    cells = {(a % 8, 9*a//m) for a in direct}
    require(len(cells) < 72 and margin(r, index, 3) < 1, "negative control")
    print("exhaustive lifts, endpoints, occupied cells of 72", r, len(direct), len(cells))


def check_witness(p, fixed, factors, z):
    """Verify signs, phases and the fixed-base relationships from Y onward."""
    m = (1 << p)-1
    e = (m-1)//(2*p)
    require(z % fixed == 1 and gcd(z, m) == 1, "invalid multiplier")
    b = 3*pow(z, 2*p, m) % m
    y = pow(b, e, m)
    require(y == pow(3, e, m)*pow(z, m-1, m) % m, "intermediate power")
    for f in factors:
        k = (f-1)//(2*p)
        require(pow(b, k, f) == pow(3, k, f), "base phase")
        require(pow(y, k, f) == pow(3, e*k, f), "intermediate phase")
    a = pow(y, 2*p, m)
    require(a == pow(b, m-1, m) and a % fixed == pow(3, m-1, fixed), "type 1")
    require(pow(3*pow(y, p, m), 2, m) == 9*a % m, "type 3 relation")
    return a


def all_cells(p, fixed, factors, width):
    """Find explicit witnesses for every cell by walking z, without Fourier sums."""
    m = (1 << p)-1
    require(m == fixed*prod(factors), "control product")
    require(all(fmpz(f).is_prime() for f in (p, fixed, *factors)), "primality")
    ratio = margin(prod(factors), indices(p, factors), width)
    require(ratio > 1, "insufficient analytic margin")
    cells = set()
    for j in range(20_000):
        z = 1+fixed*j
        if gcd(z, m) != 1:
            continue
        b = 3*pow(z, 2*p, m) % m
        a = pow(b, m-1, m)
        cell = a % (1 << width), 9*a//m
        if cell not in cells:
            require(check_witness(p, fixed, factors, z) == a, "witness mismatch")
            cells.add(cell)
        if len(cells) == 9 << width:
            break
    require(len(cells) == 9 << width, "missing explicit cell")
    print("p, hidden primes, width, covered cells, margin",
          p, len(factors), width, len(cells), float(ratio))


def full_word(proof):
    """Use the archived word pair as a stress input on a different, small modulus."""
    p, q = 281, 80_929
    m = (1 << p)-1
    f = m//q
    require(m == q*f and all(fmpz(v).is_prime() for v in (p, q, f)), "factorization")
    index = indices(p, [f])
    ratio = margin(f, index, 64)
    require(ratio > 1, "64-bit analytic margin")
    radix = 1 << 64
    word = int(proof["type1"], 16)
    other = int(proof["type3"], 16)
    carry = proof["quotient"]
    actual = pow(3, m-1, m)
    require(actual % radix != word, "need distinct fixed-base endpoint")
    require(actual % q == pow(3, f-1, q), "prime complement")
    start = (carry*m+8)//9
    start += (actual-start) % q
    start += q*((word-start)*pow(q, -1, radix) % radix)
    order = (f-1)//index[f]
    exponent = 2*p*(m-1)
    inverse = pow(exponent, -1, order)
    target = pow(actual, order, f)
    for j in range(10_000):
        a = start + j*q*radix
        if pow(a, order, f) != target:
            continue
        root = pow(a*pow(actual, -1, f), inverse, f)
        z = root + f*((1-root)*pow(f, -1, q) % q)
        require(check_witness(p, q, [f], z) == a, "reconstruction")
        require(9*a//m == carry and a % radix == word and
                (9*a % m) % radix == other, "word or carry")
        print("64-bit control p, missing bits, index, margin, first offset",
              p, f.bit_length(), index[f], float(ratio), j)
        return
    raise AssertionError("control witness missing")


def exceptional_bound(parents, bits):
    """Apply the Euler product bound from bulk.md under its divisibility model."""
    with localcontext() as context:
        context.prec = 60
        two = Decimal(2)
        rho = Decimal(1)/256
        s = Decimal(3)/34
        alpha = s+rho
        t = alpha/2-rho
        return (Decimal(parents)*(1+1/rho)*Decimal("40.405584").exp()
                * two**(118*alpha-t*(bits-32)))


if __name__ == "__main__":
    ctx.threads = 1
    stats, depths, _ = catalogue()
    require(stats["parents"] == 3533 and 2*max(depths) < 2**32, "archive range")
    exhaustive()
    all_cells(59, 179951, [3203431780337], 4)
    all_cells(79, 2687, [202029703, 1113491139767], 6)
    all_cells(113, 3391, [23279, 65993, 1868569, 1066818132868207], 4)
    full_word(stats["proof"])
    bound = exceptional_bound(stats["parents"], 4096)
    require(bound < Decimal(2)**-82, "exception bound")
    print("modeled archive upper bound at 4096 bits", float(bound))
