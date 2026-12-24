"""Test the short exact terminal power for low-order errors between sampled values."""

from collections import Counter
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz

from gfn_discovery_parity_price import N, VARIABLE, grid, small_powers
from gfn_discovery_quarter_mask import first, second
from gfn_doubled_order import factors
from gfn_rectangular_stream import COMPARE, CONVERT, PRODUCT, SECOND, SQUARE, YEAR


BITS = 37
SMALL = 8


def bounded_power(prime, bound):
    """Largest power of prime at most bound, including exponent zero."""
    power = 1
    while power*prime <= bound:
        power *= prime
    return power


def decisions(y, modulus, sides):
    sign, branches, _ = grid.carry.side_tree(y, modulus, sides)
    return sign == modulus-1, tuple(x != modulus-1 for x in branches)


def short_group(modulus):
    """Enumerate all ratios of order through eight and close under products."""
    generators = {}
    for x in range(1, modulus):
        value = x
        for j in range(1, SMALL+1):
            if value == 1:
                generators[x] = j
                break
            value = value*x % modulus
    group = {1}
    for x, order in generators.items():
        if x not in group:
            powers = [pow(x, i, modulus) for i in range(order)]
            group = {v*u % modulus for v in group for u in powers}
    assert all(pow(x, lcm(*range(1, SMALL+1)), modulus) == 1 for x in group)
    return generators, group


def exhaust():
    counts = Counter()
    for base in (20, 28, 40, 56, 100, 140, 196, 200):
        m = base**2
        modulus = m+1
        prime = bool(fmpz(modulus).is_prime())
        odd = factors(base)
        sides = sorted((q**e for q, e in odd.items()), reverse=True)
        w = prod(sides)
        index = w//prod(odd)
        assert index**2 < modulus and index <= (m & -m)**2
        z = prod(bounded_power(p, SMALL) for p in [2, *odd])
        exponent, rem = divmod(m, 2*w*z)
        assert rem == 0
        exact = pow(3, m//(2*w), modulus)
        prefix = pow(3, exponent, modulus)
        assert pow(prefix, z, modulus) == exact
        ratios, group = short_group(modulus)
        residual = lcm(*range(1, SMALL+1))//z
        assert gcd(residual, m) == 1
        counts["small ratios"] += len(ratios)
        for x in group:
            y = pow(prefix*x, z, modulus)
            sign, leaves, _ = grid.carry.side_tree(y, modulus, sides)
            for divisor, result in zip([1, *sides], [sign, *leaves], strict=True):
                expected = pow(3, m//(2*divisor), modulus)*pow(x, z*w//divisor, modulus)
                assert result == expected % modulus
            raised = pow(y, residual, modulus)
            equivalent = pow(pow(3, residual, modulus), m//(2*w), modulus)
            assert raised == equivalent
            if prime:
                assert y == exact and sign == m
                counts["prime products"] += 1
            else:
                counts["composite products"] += 1
                counts["surviving discrepancies"] += y != exact
            if sign == m:
                assert decisions(raised, modulus, sides) == decisions(y, modulus, sides)
                if m not in leaves:
                    assert prime
                    counts["all tests passed"] += 1
            if x not in ratios:
                counts["products above cap"] += 1
    assert min(counts.values()) and counts["surviving discrepancies"] > 0
    print("Low order and generated products", dict(counts))


def controls():
    # A true prime whose side at 25 can be erased by an order-five ratio.
    modulus = 8_410_001
    m = modulus-1
    assert m == 2900**2 and fmpz(modulus).is_prime()
    sides = [29, 25]
    w = prod(sides)
    z = 40
    exact = pow(3, m//(2*w), modulus)
    side = pow(exact, 29, modulus)
    assert side == 1_105_109 and decisions(exact, modulus, sides) == (True, (True, True))
    weak = z//5
    ratio = pow(-side, (-pow(29*weak, -1, 5)) % 5, modulus)
    assert ratio != 1 and pow(ratio, 5, modulus) == 1
    altered = pow(pow(3, m//(2*w*weak), modulus)*ratio, weak, modulus)
    assert decisions(altered, modulus, sides) == (True, (True, False))
    assert pow(pow(3, m//(2*w*z), modulus)*ratio, z, modulus) == exact
    print("Order-five ratio, clean and damaged side", ratio, side, pow(altered, 29, modulus))

    # Removing one two allows an order-eight ratio to flip the full sign.
    modulus = 401
    exact = pow(3, 40, modulus)
    assert decisions(exact, modulus, [5]) == (True, (True,))
    eight = pow(3, 50, modulus)
    assert pow(eight, 4, modulus) == 400
    assert pow(3*eight, 40, modulus) == exact
    assert not decisions(pow(9*eight, 20, modulus), modulus, [5])[0]
    # An order 25 error lies outside the toy cap and survives the full tail.
    high = pow(3, 64, modulus)
    assert pow(high, 25, modulus) == 1 and pow(high, 5, modulus) != 1
    assert decisions(pow(3*high, 40, modulus), modulus, [5]) == (True, (False,))

    modulus = 785
    ratio = next(x for x in range(2, modulus) if pow(x, 3, modulus) == 1)
    assert pow(ratio, 56, modulus) != 1 and pow(ratio, 56*3, modulus) == 1
    # Nonzero interiors can annihilate both sides of a weighted equality.
    samples = [3, 5, 157, 1]
    weights = [1, 3, 5]
    left = prod(pow(x, w, modulus) for x, w in zip(samples[1:], weights, strict=True))
    right = prod(pow(x, 4*w, modulus) for x, w in zip(samples[:-1], weights, strict=True))
    assert left % modulus == right % modulus == 0
    assert all(samples) and gcd(samples[-1], modulus) == 1 and gcd(prod(samples), modulus) > 1
    assert pow(samples[0], 4**3, modulus) != samples[-1]
    print("Composite order-three ratio, residual, nonunit product", ratio,
          pow(ratio, 56, modulus), prod(samples) % modulus)


def positive_rows():
    """Move weighted interior samples right so a unit endpoint forces unit samples."""
    checks = Counter()
    for modulus in (401, 785):
        for middle in ((5, 157), (3, 7)):
            inputs = (3, *middle, 1)
            for s1 in range(8, 16):
                for s2 in range(8, 16):
                    for s3 in range(8, 16):
                        weights = (s1, s2, s3)
                        common = residue = 1
                        direct = pow(inputs[0], 4*s1, modulus)
                        for j in (1, 2):
                            u, v = weights[j-1], weights[j]
                            assert 1 <= 2*v-u < 24
                            common *= pow(inputs[j], v, modulus)
                            residue *= pow(inputs[j], 2*v-u, modulus)
                            direct *= pow(inputs[j], 4*v-u, modulus)
                        right = pow(inputs[0], 4*s1, modulus)*common**2*residue % modulus
                        assert right == direct % modulus
                        if gcd(prod(inputs), modulus) == 1:
                            assert gcd(right, modulus) == 1
                            checks["unit"] += 1
                        else:
                            assert gcd(right, modulus) > 1 and right != 1
                            checks["nonunit"] += 1
    print("Positive row checks", dict(checks))


def length(base, divisor):
    """Enclose floor(log2(base^N/divisor)) twice, avoiding a huge numerator."""
    assert pow(base, N, divisor) == 0 and N == 1 << 21
    lower = upper = base
    shift = 0
    for _ in range(21):
        trim = max(0, (upper*upper).bit_length()-divisor.bit_length()-128)
        lower = lower*lower >> trim
        upper = -(-upper*upper >> trim)
        shift = shift*2+trim
    steps = shift+(lower//divisor).bit_length()-1
    assert steps == shift+(upper//divisor).bit_length()-1
    with ctx.workprec(192):
        logged = (N*arb(base).log()-arb(divisor).log())/arb(2).log()
        assert logged.floor().unique_fmpz() == steps
    return steps


def tariff(squares, multiplies):
    return squares*SQUARE+multiplies*PRODUCT+CONVERT+COMPARE


def fixtures():
    for plan, expected in ((first(), 328_310_587), (second(), 330_619_678)):
        base = plan.radix
        fields = [q for q, *_ in plan.fields[:5]]
        odd = [*fields, *factors(plan.d)]
        w = plan.s**2*prod(small_powers(plan.d))
        z = prod(bounded_power(q, 1 << BITS) for q in [2, *odd])
        assert z == (w//prod(odd)) << BITS
        plain = N*((plan.d & -plan.d).bit_length()-1)-1
        before = length(base, 2*w)
        after = length(base, 2*w*z)
        assert before == expected+plain
        assert before-after in (z.bit_length()-1, z.bit_length())
        pad = before-after-BITS
        assert pad > 0 and expected-pad == after-(plain-BITS)
        shift = (plan.d & -plan.d).bit_length()-1
        for p in (1009, 10007):
            # The true exponent mod (p-1) by exact division before reduction.
            old = pow(base, N, 2*w*(p-1))//(2*w)
            denominator = w*(z >> BITS)
            mixed = pow(base >> shift, N, denominator*(p-1))//denominator
            y = pow(3, mixed, p)
            y = pow(y, pow(2, plain-BITS, p-1), p)
            assert pow(y, z, p) == pow(3, old, p)
        squares, multiplies, _, _ = grid.power_cost(z)
        print("Plan, old mixed and plain, new mixed and plain, squares, multiplies, extra ns",
              plan.d, expected, plain, after-plain+BITS, plain-BITS, squares, multiplies,
              tariff(squares, multiplies))


def ceilings():
    multipliers = [d for d in range(458, 639, 2) if d % 3]
    assert len(multipliers) == 61 and len(VARIABLE) == 58
    assert all((q-1) % (1 << 19) == 0 and fmpz(q).is_prime() for q in VARIABLE)
    assert all(q > (1 << 29) for q in VARIABLE)
    for bits in range(37, 61):
        limit = 1 << bits
        fields = [bounded_power(q, limit) for q in VARIABLE]
        assert all(z in (q, q*q) for q, z in zip(VARIABLE, fields, strict=True))
        largest = prod(sorted(fields, reverse=True)[:5])
        prices = []
        for d in multipliers:
            odd = factors(d)
            sides = prod(small_powers(d))
            small = prod(bounded_power(p, limit) for p in odd)
            assert pow(d, N, 2*limit*sides*small) == 0
            if bits == BITS:
                assert small == sides//prod(odd) and largest*small < 1 << 224
            width = (largest*small).bit_length()
            # Every product of five field powers is one modulo 2^19.
            low = small % (1 << 19)
            products = width-19+low.bit_count()-1
            squares = width+bits-1
            prices.append((tariff(squares, products), squares, products, d))
        charge, squares, products, d = max(prices)
        if bits in (37, 40, 48, 58, 60):
            print("Bits, largest priced d, squares, products, ns per copy, three-copy primary years",
                  bits, d, squares, products, charge, charge*3*1_582_313/(SECOND*YEAR))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    exhaust()
    controls()
    positive_rows()
    fixtures()
    ceilings()
