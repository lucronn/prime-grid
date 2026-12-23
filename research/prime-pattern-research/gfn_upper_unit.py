"""Complete lifted dyadic symbols in small quotient algebras."""

from itertools import combinations
from math import gcd, prod

from flint import fmpz_mod_poly_ctx

from gfn_conjugate_spin import complete_factors
from gfn_symbol_lift import orbits


def local(base, q, a, b):
    lower = 1 << a
    upper = 1 << b
    group = range(1, upper, lower)
    places = orbits(group, q, upper)
    degree = len(places[0])
    h = (q**degree-1)//upper
    y = fmpz_mod_poly_ctx(q).gen()
    modulus = y**(upper//lower)-pow(base, -1, q)
    powers = [pow(y, j, modulus) for j in range(upper)]
    assert pow(y, upper//2, modulus) == -powers[0]

    def code(index):
        answer = powers[0]
        for orbit in places:
            g = orbit[0]
            value = 1-powers[g*index % upper]
            answer = answer*pow(value, h*pow(g, -1, upper), modulus) % modulus
        # The same abstract root must describe all components of the quotient.
        return powers.index(answer)

    uniformizer = code(1)
    chosen = (code(1+lower//2)-uniformizer) % upper
    last = (code(1+upper//2)-uniformizer) % upper
    if b > a:
        assert last == (upper//2)*uniformizer % upper
    return degree, (uniformizer, chosen, last)


def check():
    a = 3
    panels = {b: {} for b in range(a, a+3)}
    degrees = {}
    repeated = composite = 0
    for base in range(2, 161, 2):
        n = base**(1 << (a-1))+1
        factors = complete_factors(n, 1 << a)
        assert factors and prod(factors) == n
        repeated += len(set(factors)) < len(factors)
        composite += len(factors) > 1
        for b, panel in panels.items():
            rows = []
            for q in factors:
                degree, row = local(base, q, a, b)
                degrees[degree] = degrees.get(degree, 0)+1
                rows.append(row)
            values = tuple(sum(column) % (1 << b) for column in zip(*rows, strict=True))
            panel[base] = values
            if b > a:
                assert tuple(v % (1 << (b-1)) for v in values[:2]) == panels[b-1][base][:2]
    print("Bases, composite, repeated, place degrees", len(panels[a]), composite, repeated, degrees)
    assert repeated and set(degrees) == {1, 2, 4}
    for b, panel in panels.items():
        tested = ties = false_ties = distinct = sign_changes = 0
        for left, right in combinations(panel, 2):
            gap = right-left
            if gap % 4:
                continue
            for i in (0, 1):
                period = 1 << (b+2-i)
                order = (1 << b)//gcd(1 << b, panel[left][i]-panel[right][i])
                assert order == period//gcd(period, gap)
                tested += 1
                ties += order == 1
                false_ties += order == 2
            if b > a:
                changed = panel[left][2] != panel[right][2]
                assert changed == (gap % 8 != 0)
                sign_changes += changed
                distinct += panel[left][0] != panel[right][0] and gap % (1 << (b+1)) == 0
        print("b, ratio checks, ties, false half ties, new sign splits, last sign changes",
              b, tested, ties, false_ties, distinct, sign_changes)
        assert false_ties and (b == a or distinct)


def series(base, a, b):
    """Accumulate four times the index before the final exact division by four."""
    modulus = 1 << (b+2)
    half = 1 << (a-1)
    total = 0
    for j in range(1, 2*(b+3)):
        odd = j//(j & -j)
        term = (base**j//(j & -j))*pow(odd, -1, modulus)
        total += term if (j//half) % 2 else -term
    assert total % 4 == 0
    return (total % modulus)//4


def quarter_log(base, b):
    # Squaring removes the sign of the odd argument.
    return (pow(1-base, 1 << b, 1 << (2*b+2))-1) >> (b+2)


def absolute():
    for a, limit in ((3, 160), (4, 64), (5, 48)):
        panels = {b: {} for b in range(a, a+4)}
        skipped = []
        crossover = symbols = cross = aliases = full_cross = 0
        for base in range(2, limit+1, 2):
            n = base**(1 << (a-1))+1
            factors = complete_factors(n, 1 << a)
            if factors is None:
                skipped.append(base)
                continue
            valuation = (base & -base).bit_length()-1
            cut = valuation*(1 << (a-1))-a
            for b, data in panels.items():
                modulus = 1 << b
                rows = [local(base, q, a, b)[1] for q in factors]
                uniformizer, chosen, _ = [sum(col) % modulus for col in zip(*rows, strict=True)]
                index = series(base, a, b)
                opposite = series(-base, a, b)
                assert uniformizer == index
                assert chosen == ((1+(1 << (a-1)))*opposite-index) % modulus
                gap = (index-quarter_log(base, b)) % modulus
                assert gcd(gap, modulus) == 1 << min(cut, b)
                symbols += 2
                crossover += b == cut+1
                data[base] = uniformizer, chosen, cut
        for b, data in panels.items():
            period = 1 << (b+2)
            for first, second in combinations(data, 2):
                equal = (first-second) % period == 0
                mirror = (first+second-2) % period == 0
                assert (data[first][:2] == data[second][:2]) == equal
                full_cross += (first-second) % 4 != 0
                if b <= min(data[first][2], data[second][2]):
                    assert (data[first][0] == data[second][0]) == (equal or mirror)
                    cross += (first-second) % 4 != 0
                    aliases += mirror
        print("a, symbols, first log changes, all cross pairs, log cross pairs, mirrors, skipped",
              a, symbols, crossover, full_cross, cross, aliases, skipped)
    checked = 0
    for b in range(24, 36):
        for endpoint in (3256033567 << 8, 3536515888 << 8):
            for offset in (0, 2, 4, 16, 32):
                for base in (endpoint+offset, -endpoint-offset):
                    assert series(base, 24, b) == quarter_log(base, b)
                    checked += 1
    print("Physical-width series and dyadic log checks", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all place and tower checks")
    check()
    absolute()
