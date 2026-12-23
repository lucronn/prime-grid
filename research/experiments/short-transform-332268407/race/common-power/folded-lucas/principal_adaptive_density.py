"""Density bounds and finite checks for prime selection with many parameters."""

from itertools import combinations, product
from math import gcd, isqrt, log, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly


def thresholds(multiplier, independent, union):
    probability = arb(multiplier)/(99_999_999*arb(10).log())
    iid = -arb(2).log()/(1-probability).log()
    arbitrary = 1/(2*probability)
    assert independent-1 < iid < independent
    assert union-1 < arbitrary < union
    print("multiplier ceiling, modeled p, iid, union, 13p", multiplier,
          probability.str(10), independent, union, (13*probability).str(10))


def affine(bits, start, ceiling, independent, union):
    degree = arb(2)**bits
    cutoff = arb(2)**start
    content = 258*degree*(degree+2)
    tail = (degree**2+degree+2**78+content/start)/cutoff
    bound = (cutoff.log()+5)*(1+tail).exp()
    print("affine L,J,log tail,upper", bits, start, tail.str(12), bound.str(15))
    assert bound < ceiling
    thresholds(ceiling, independent, union)


def grh(bits, start, ceiling, independent, union):
    degree = arb(2)**bits
    cutoff = arb(2)**start
    ln2 = arb(2).log()
    assert cutoff.log() > 88
    b0 = 2*degree**2*(518+2*start)
    b1 = 4*degree**2
    # Sylvester determinant and factor-height estimates at the first band.
    height = degree*(514+2*start)
    assert 2*degree*((height+degree+3*bits+2)*ln2) < b0
    assert 3*bits+2 < degree
    # All the bounds vary affinely with the band index, with lower slope.
    assert 4*degree**2*ln2 < b1

    a0 = (arb(129)/160*b0
          +(degree+1)/16*(arb(129)/32*cutoff.log()+arb(65)/16))
    a1 = arb(129)/160*b1+(degree+1)/16*arb(129)/32*ln2
    c = 1/arb(2).sqrt()
    geometric = 1/(1-c)
    total = (a0*geometric+a1*c*geometric**2)/cutoff.sqrt()
    total += 10*degree*(b0+b1)/(cutoff*cutoff.log())
    total += (2*degree**2+2*degree)*4/(3*cutoff**2)
    total += (5+degree*2**78)/cutoff
    mertens_error = ((5*cutoff.log()+8)/16+2)/cutoff.sqrt()
    bound = cutoff.log()*(arb.const_euler()+mertens_error+total).exp()
    assert bound < ceiling
    print("GRH L,J,log tail,upper", bits, start, total.str(12), bound.str(15))
    thresholds(ceiling, independent, union)


def constants():
    ln2 = arb(2).log()
    assert 2*ln2+2*(ln2/4+(ln2+1)/2) < 4
    assert arb(1)/(2*arb.pi())+arb(2)/88 < arb(1)/5
    assert arb(1)/(8*arb.pi())+arb(2)/88**2+arb(1)/88 < arb(1)/16
    assert 31_536_000 // 2_256_001 == 13
    affine(29, 84, 175, 912_017, 657_882)
    affine(2_000_030, 4_000_100, 7_537_000, 21, 16)
    grh(29, 152, 191, 835_618, 602_771)
    grh(4_126, 16_584, 20_474, 7_796, 5_624)
    grh(1_750_030, 7_000_200, 8_643_000, 19, 14)
    grh(2_000_030, 8_000_200, 9_878_000, 16, 12)


def case(index, x, y, z):
    if index == 0:
        return (1+z*z)*x+y*y+z+5, (x-1)*(y+z)
    if index == 1:
        return (y*x+1)*(x+z), (x-1)*(y+z)
    if index == 2:
        return x*x+y*y, y*z
    return x**4+4*y**4+z*z, x*x+y*y+2*z


def local_count(index, q):
    return sum(p % q == 0 and r % q != 0 for p, r in
               (case(index, x, y, z) for x, y, z in product(range(q), repeat=3)))


def compare_lines():
    """Compare the exact box specialization, resultant exceptions and full fields."""
    primes = (5, 7, 11, 13, 17, 19, 23)
    variable = fmpz_poly([0, 1])
    width = 37
    for index, degree in enumerate((3, 3, 2, 4)):
        lines = []
        bad = 0
        for y, z in product(range(width), repeat=2):
            p, r = (fmpz_poly(v) if isinstance(v, int) else v
                    for v in case(index, variable, y, z))
            determinant = p.resultant(r)
            if p.degree() <= 0 or determinant == 0:
                bad += 1
                lines.append((p, r, None, 0))
            else:
                # Always use a single factor, even on reducible specializations.
                selected = p.factor()[1][0][0]
                lines.append((p, r, selected, determinant))
        assert bad <= (2*degree**2+2*degree)*width
        good_roots = lost = 0
        for q in primes:
            full = local_count(index, q)
            lower = observed = 0
            for p, r, selected, determinant in lines:
                hits = sum(int(p(x)) % q == 0 and int(r(x)) % q != 0
                           for x in range(q))
                observed += hits
                if selected is not None:
                    count = sum(int(selected(x)) % q == 0 for x in range(q))
                    if determinant % q:
                        assert count <= hits
                        lower += count
                    else:
                        lost += count
            assert lower <= observed <= ((width+q-1)//q)**2*full
            good_roots += lower
            if index == 0:
                # A(X)=1+z² and b=y²+z+5. Evaluate A^2 Q(-b/A).
                eligible = sum((1+z*z)*(-(y*y+z+5)-(1+z*z))*(y+z) % q != 0
                               for y, z in product(range(q), repeat=2))
                assert eligible <= full
        print("case, lines, bad, selected protected roots, dropped roots",
              index, len(lines), bad, good_roots, lost)


def branch_check():
    """A finite CRT decision tree, then counterexamples to unscreened uniformity."""
    # Read mod 3. In each branch request exactly one other prime.
    leaves = {}
    for x, y in product(range(105), repeat=2):
        first = (x+y) % 3
        queried, fresh = (5, 7) if first else (7, 5)
        second = (x*y) % queried
        row = leaves.setdefault((first, second, fresh), [0]*(fresh*fresh))
        row[(x % fresh)*fresh+y % fresh] += 1
    for (first, second, q), row in leaves.items():
        assert min(row) == max(row) > 0
        # The choice of shift depends on the entire earlier path.
        shift = first+second
        accepted = hits = 0
        for x, y in product(range(q), repeat=2):
            if x*y % q:
                accepted += row[x*q+y]
                hits += row[x*q+y]*int((x*y+shift) % q == 0)
        assert hits*(q-1) == accepted*int(shift % q != 0)
    for q in (5, 7, 11, 13):
        fixed = [sum((x+shift) % q == 0 for x in range(q)) for shift in (0, 1)]
        switched = sum((x+int(x % q == 0)) % q == 0 for x in range(q))
        guarded = sum(x % q == 0 for x in range(q) if x % q != 0)
        assert fixed == [1, 1] and switched == guarded == 0
    print("CRT branches verified", len(leaves))


def calibration():
    primes = [p for p in range(2, 2817) if all(p % d for d in range(2, isqrt(p)+1))]
    wheel = prod(p for p in primes if p <= 97)
    large = [p for p in primes if p > 1024]
    for m in (29, 37, 41):
        # Both input variables are already prime. Count their nonzero classes only.
        factor = 1.
        for q in primes:
            if q > 1024:
                break
            failure = 0.
            if q > 97 and (1+(1 << (m+1))) % q:
                failure = 1/(q-1)
            factor *= (1-failure)/(1-1/q)
        values = [1+((2+3*x*y) << m) for x, y in combinations(large, 2)]
        live = [n for n in values if gcd(n, wheel) == 1]
        assert len(values) == len(set(values))
        proved = sum(bool(fmpz(n).is_prime()) for n in live)
        assert proved == sum(pow(3, (n-1)//2, n) == n-1 for n in live)
        estimated = sum(factor/log(n) for n in live)
        print("m, pairs, survived, Proth primes, truncated estimate",
              m, len(values), len(live), proved, round(estimated, 2))


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    constants()
    compare_lines()
    branch_check()
    calibration()
    print("CPU seconds", round(process_time()-start, 4))
