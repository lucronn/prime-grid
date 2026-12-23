"""Check the signed-additive regions and sensitivity of the thirteen-field price."""

from itertools import product
from math import prod

from flint import arb, ctx, fmpz_mat

from gfn_discovery_odd_189_cost import grid, reference
from gfn_discovery_smooth_quadratic_cost import CONTROL, GROUP, OLD, shapes
from gfn_discovery_smooth_twist import K, RATES
from gfn_discovery_thirteen_binary import BANK, WORD
from gfn_discovery_thirteen_fold import lines, marginal_checks, pair_input, prepare
from gfn_discovery_thirteen_price import (
    EARLY_YEARS, F, H, KEYS, R, SETUP, comparison, price, witness_price,
)


WORDS = R*H*F
FEE = .5


def log_bits(x):
    return arb(x).log()/arb(2).log()


def projection(group):
    """Absolute determinant exponents of the integer map before central products."""
    powers = {2: 0, 3: 0, 5: 0}
    words = largest = 0
    for (twos, threes, fives, negative), copies in shapes(group).items():
        size = 2**twos*3**threes*5**fives
        words += size*copies
        largest = max(largest, size)
        # Hold the last negative two-axis out for the field-specific split.
        powers[2] += (twos-bool(negative))*size*copies//2
        for d, a in ((3, threes), (5, fives)):
            if a:
                n = d**a
                directions = (n-1)//(d-1)
                twice = a+directions*((a-1)*(d-1)+1)
                assert twice % 2 == 0
                powers[d] += (twice//2)*(size//n)*copies
    assert words == prod(group)
    return powers, largest


def determinants():
    for d, maximum in ((3, 3), (5, 2)):
        for a in range(1, maximum+1):
            matrix = fmpz_mat([list(row) for _, _, row in lines(d, a)])
            n = d**a
            directions = (n-1)//(d-1)
            squared = n*((n//d)**(d-1)*d)**directions
            assert int(matrix.det())**2 == squared
    assert marginal_checks() == 45
    for group in ((5, 7), (7, 13), (5, 11), (11, 31)):
        _, basis, links = prepare(group)
        before = basis.copy()
        for target, source in links:
            basis[target] += basis[source]
        det = abs(int(fmpz_mat(basis.tolist()).det()))
        assert det == abs(int(fmpz_mat(before.tolist()).det()))
        e, _ = projection(group)
        assert det == 2**pair_exponent(group)*prod(d**a for d, a in e.items())

    for q in GROUP:
        rows = [row for s in (0, 1, -1) for row in pair_input(q, s).tolist()]
        assert abs(int(fmpz_mat(rows).det())) == 2**((q-1)//2)

    # With one sign fixed, both parity blocks give the same Walsh matrix.
    for t in range(1, len(GROUP)+1):
        n = 1 << (t-1)
        matrix = fmpz_mat([[(-1)**((i & j).bit_count()) for i in range(n)] for j in range(n)])
        assert int(matrix.det())**2 == n**n
        assert matrix.transpose()*matrix == fmpz_mat(n, n, [
            n*int(i == j) for i in range(n) for j in range(n)])

    p_bits = pair_exponent(GROUP)
    w_bits = 0
    for axes in product((False, True), repeat=len(GROUP)):
        t = sum(axes)
        if t:
            multiplicity = prod((q-1)//2 for q, use in zip(GROUP, axes) if use)
            w_bits += multiplicity*(t-1)*(1 << (t-1))
    assert 2*w_bits == 2*p_bits-R+1
    powers, largest = projection(GROUP)
    common = sum(a*log_bits(d) for d, a in powers.items())
    scale = 1 << len(GROUP)
    assert largest == 2700
    print("P, W, E powers", p_bits, w_bits, powers)
    print("Map log2 determinants", float(common+p_bits), float(common+w_bits))
    return ((common+p_bits, largest*scale*scale),
            (common+w_bits, largest*scale*(scale//2)))


def pair_exponent(group):
    return sum((q-1)//2*(prod(group)//q) for q in group)


def correction_bits(maps, centered):
    """Lower bound on log2 trace counts, averaged over the 13 field planes."""
    bits = arb(0)
    for p in BANK:
        assert (p*p-1) % R == 0 and p % R == R-1
        residues = R*log_bits(p)
        image = log_bits((p+1)//2)+(R-1)//2*log_bits((p*p+1)//2)
        for index, (det, norm) in enumerate((*maps, *reversed(maps))):
            assert norm+1 < p
            width = p if centered and index == 3 else WORD
            support = residues if index < 2 else image
            contribution = det+support-R*log_bits(width+norm)
            assert contribution > 0
            bits += contribution
    return bits/(R*F)


def report():
    maps = determinants()
    amount = price(2, FEE, restore=True)-3*WORDS
    control = reference(2)-11*CONTROL+FEE*CONTROL*(88+36*11)
    extra = witness_price()
    assert (amount, control) == (2_536_858_534, 2_696_019_968)
    print("Arithmetic prices, optimized reference", amount, control, OLD)

    def compare(cost, unfused=False):
        return comparison(2, FEE, cost, extra, KEYS, KEYS+SETUP, unfused)

    fixed, best, depth, work = compare(amount)
    print("Fixed and best gaps, total, depth", fixed, best, best+OLD, depth)
    assert round(fixed, 3) == 1476.292 and round(best, 3) == -2629.076
    lo, hi = amount, control
    for _ in range(48):
        middle = (lo+hi)/2
        if compare(middle)[1] < 0:
            lo = middle
        else:
            hi = middle
    assert compare(lo)[1] < 0 <= compare(hi)[1] and hi-lo < .0001
    allowance = (hi-amount)/(WORDS*FEE)
    response = (hi/control)*(11*CONTROL/WORDS)
    print("Tie price, ratio, sums, response per extra old sum", hi, hi/control, allowance, response)
    print("Unfused dot allowance", allowance+3.5*response)
    print("Nonscreen density stress at tie", work/compare(hi)[3])
    for rate in map(float, RATES):
        window = rate*(hi-amount)/control
        print("Step proxy and tie ms, slack us, MB at 160/240/320 GB/s",
              rate*amount/control, rate*hi/control, 1000*window,
              [bw*window for bw in (160, 240, 320)])
    print("One spill and reload, MB and us at 320 GB/s", 8*WORDS/1e6, 8*WORDS/320e3)
    print("Varying dot, cross pair, exit pairs MB", 4*R*(7*9+6*3)/1e6,
          8*R*F/1e6, 8*WORDS/1e6)
    for centered in (False, True):
        bits = correction_bits(maps, centered)
        print("Centered:", centered, "lower bits per word", bits)
        for choices, fee in ((2, .5), (3, .5), (5, .5), (6, .5), (9, .5), (5, 1)):
            sums = bits/log_bits(choices)*(fee/FEE)
            bill = amount+float(sums)*WORDS*FEE
            _, gap, bits_at, scaled = compare(bill)
            dot_gap = compare(bill, True)[1]
            verify = grid(scaled, KEYS+SETUP, K)
            assert abs(verify+(KEYS-1)*EARLY_YEARS-OLD-gap) < .001
            assert (sums > allowance) == (gap > 0)
            print("Choices, fee, equivalent sums, old sums at tie, gaps fused/unfused, depth",
                  choices, fee, round(float(sums), 6), round((float(sums)-allowance)/response, 6),
                  round(gap, 3), round(dot_gap, 3), round(bits_at, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact determinant and pricing checks")
    with ctx.workprec(128):
        report()
