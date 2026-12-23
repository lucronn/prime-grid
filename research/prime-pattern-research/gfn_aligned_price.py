"""Conditional supply, full-order proof and cost of the four-factor GFN grid."""

from collections import Counter
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import gcd, prod

from flint import arb, ctx

from gfn_aligned_grid import N, PRIMES, SHIFT, SIZE, axes
from gfn_aligned_supply import HIGH, LOW, fields
from gfn_cell_budget import RECOVERY, YEAR, carry, tariff
from gfn_coded_rows import RATES
from gfn_packing_floor import ORIGINAL
from gfn_pair_envelope import INFLATION
from gfn_progression_price import EARLY


LIVE = 5_315_944
PLAIN = 12*N-1
TARGETS = {
    D(1): (D(".500088250031"), D("112353.622917"), D("125907.975915")),
    D(".99"): (D(".500088407582"), D("113470.930130"), D("127163.444289")),
}
PRICES = (("earlier", D("6.450033048"), D("6.313053088")),
          ("slower", D("7.252794350"), D("7.198244316667")))
COUNT_REDUCTION = D(49*N)/ORIGINAL


def power_cost(exponent):
    return exponent.bit_length()-1, exponent.bit_count()-1, 1, 1


def terminal_axis(axis, finish):
    # Each exponent in this half of the tree is paid once. The root's
    # exponent is used to start the opposite subtree. Only X finishes.
    maxima = [0]*4
    weights = [int(D(str(r))*10**6) for r in RATES]
    biggest = largest_index = worst_ns = 0
    smallest = 1 << 480
    miss = Fraction(0)
    for value, positions, residual in axis:
        primes = [PRIMES[j] for j in positions]+list(carry.grid.factors(residual))
        powers = [carry.grid.component(r, 37) for r in primes]
        w = prod(powers)
        assert pow(value, 16, w) == 0
        biggest, smallest = max(biggest, w), min(smallest, w)
        largest_index = max(largest_index, w//prod(primes))
        miss = max(miss, sum(Fraction(1, v) for v in powers))
        full, sides, counts = carry.side_tree(3, 77, powers)
        assert full == pow(3, w, 77)
        assert sides == [pow(3, w//r, 77) for r in sorted(powers, reverse=True)]
        charges = [a+b-(0 if finish else c) for a, b, c in
                   zip(counts, power_cost(w), power_cost(min(powers)), strict=True)]
        maxima = list(map(max, maxima, charges))
        worst_ns = max(worst_ns, sum(v*r for v, r in zip(charges, weights, strict=True)))
    print("Axis maximum counts, worst ns", maxima, worst_ns)
    return smallest, biggest, largest_index, miss, worst_ns


def proof_and_tariff(left, right):
    x, y = terminal_axis(left, True), terminal_axis(right, False)
    assert x[0]*y[0] > 2**318 and x[1]*y[1] < 2**437 and x[2]*y[2] < 2**290
    assert x[3]+y[3] < Fraction(2, 10**11)
    terminal = carry.pool.upward(D(10)+D(x[4]+y[4])/10**9)
    assert terminal == D("27.776973")
    q12 = fields()[11]
    assert q12 == 1004535809 and prod(PRIMES)*q12 > 2*N*(HIGH+2**24)**2
    assert 2*3**4095 < LOW**41 and 4096*41*12*4 == 8_060_928
    ctx.prec = 160
    limits = []
    for i in (0, -1):
        radix = SHIFT*left[i][0]*right[i][0]
        bits, digits = [int((N*arb(radix).log()/arb(base).log()).floor().unique_fmpz())+1
                        for base in (2, 10)]
        limits.append(bits)
        print("Width and digits", bits, digits)
        assert digits >= 100_000_000 and bits <= carry.HEIGHT
    # Charge the largest width even when it co-occurs with a large W.
    minimum = limits[0]-2-437
    maximum = limits[1]-2-318
    mixed = maximum-PLAIN
    assert 316*carry.SPAN+carry.checks.PLAIN < minimum <= maximum < 318*carry.SPAN
    assert mixed < carry.MIXED and PLAIN > 2*carry.SPAN
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    # Keep the larger old maximum for interval checks. Replace terminal
    # trees on every copy. Use the old windowed replay with fewer windows.
    replay = carry.replay
    units = replay.ROWS+(mixed+replay.WIDTH-1)//replay.WIDTH
    confirmation = 8225+D("1.10")*(maximum*replay.SQUARE+units*replay.PRODUCT+3*terminal)
    extra = 3*(terminal-fees[-1])
    fixed = bill.fixed+(41+D("1.05")*RECOVERY.TERMINAL)*extra
    fixed += 164*(confirmation-carry.window_price(fees[-1]))
    bill = replace(bill, overhead=bill.overhead+extra, fixed=fixed)
    print("Mixed, plain, side seconds, replay windows and seconds",
          mixed, PLAIN, terminal, units, confirmation)
    print("Primary overhead and retry overhead seconds, fixed years",
          bill.overhead, bill.retry, round(bill.fixed/YEAR, 9))
    return bill, mixed


def supply_variance(left):
    # The only nonunit minor case has common S and y. After elimination
    # one different exponent in x gives a reduced congruence delta*t=c.
    multiplicity = max(Counter(pair for _, pair, _ in left).values())
    assert 5**5 <= max(v for _, _, v in left) < 5**6
    for k, delta in product(range(2, 33), range(1, 6)):
        counts = Counter((a % k, (a+delta*b) % k) for a, b in product(range(k), repeat=2))
        assert max(counts.values()) == gcd(k, delta) <= 5
        assert delta != 1 or len(counts) == k*k
    # A difference gcd divisible by h forces a collision of these keys.
    keys = {h: Counter() for h in range(2, 6)}
    for _, pair, x in left:
        factors = carry.grid.factors(x)
        for h, counts in keys.items():
            counts[pair, prod(p**(v % h) for p, v in factors.items())] += 1
    collisions = [sum(v*(v-1)//2 for v in counts.values()) for counts in keys.values()]
    assert collisions == [16, 0, 0, 0]
    # Only the 16 pairs above can have a positive excess, at most 1/k².
    # Telescope over every integer k >= 1024, even for composite positions.
    variance = D(LIVE)/4+D(2*collisions[0]*SIZE)/1023
    assert variance < LIVE*(D(".25")+D(4)*(multiplicity-1)/1023)
    print("Largest x multiplicity, collisions, count variance cap",
          multiplicity, collisions, round(variance, 4))
    return variance


def schedule(bits, density, variance):
    mean = D(".90")*32*LIVE/bits
    p = RECOVERY.models.prime_rate(density*bits/79)
    target = TARGETS[density][0]

    def score(n):
        assert n < mean
        # E[(n-X)+] <= Var(X)/(4*(E[X]-n)).
        missing = variance/(4*(mean-n))
        fill = 1-missing/n
        gross = fill*(1-(1-p)**n)
        attempts = RECOVERY.capacities(n, RECOVERY.MASS)[0]+5000
        delivered, _ = RECOVERY.delivery(n, p, fill, gross, RECOVERY.MASS,
                                         (attempts, attempts), INFLATION)
        net = delivered-RECOVERY.RESIDUAL-D("1e-5")-D("1e-10")
        return net, attempts, missing

    n = int(D(1_570_382)*D("83.322")/bits/density)
    for _ in range(6):
        net, attempts, missing = score(n)
        advance = (target-net)/(p*(1-p)**n)
        if -1 < advance <= 0:
            break
        n += int(advance.to_integral_value(rounding="ROUND_CEILING"))
    below = score(n-1)[0]
    assert below < target <= net and score(n)[0] == net
    print("Depth, density, mean, jobs, attempts, expected shortage cap, adjacent scores",
          round(bits, 6), density, round(mean, 1), n, attempts, round(missing, 5),
          round(below, 12), round(net, 12))
    return n, attempts


def price(bill, mixed, depth, jobs, attempts, density):
    # Price k below 2^48 as a single early tranche and every later
    # position by the old high-band quote, retaining three extra days.
    raw = 5*(1 << (depth-24))-(1 << 48)
    screen = EARLY+D(raw)*D(".278581776")*D("1.25")/(1 << 22)/YEAR
    days = D(3*86400)/YEAR
    if depth == 81:
        assert round(screen+days, 6) == D("1953.681937")
    fixed = (bill.fixed+jobs*bill.overhead+attempts*bill.retry)/YEAR+days
    for (name, mix, plain), old in zip(PRICES, TARGETS[density][1:], strict=True):
        main = jobs*(mixed*mix+PLAIN*plain)
        retry = D("1.05")*attempts*carry.SPAN*mix
        phases = (main+retry)/(1000*YEAR)
        total = phases+fixed+screen
        projected = total-COUNT_REDUCTION*phases
        print(name, "screen, phases, nonphase, total, count transfer, % saved, speed ratio",
              *(round(v, 6) for v in (screen, phases, fixed, total, projected,
                                       100*(1-projected/old), old/projected)))
        print("Phase saving % to tie at 1, 1.25, 2 times screen price, maximum screen factor",
              *(round(100*(total-old+screen*penalty)/phases, 6)
                for penalty in (0, D(".25"), 1)), round(1+(old-projected)/screen, 6))


def study():
    left, right = axes()
    bill, mixed = proof_and_tariff(left, right)
    variance = supply_variance(left)
    for depth, density in product((81, 82, 83), TARGETS):
        bits = D(depth)+D("1.25").ln()/D(2).ln()
        jobs, attempts = schedule(bits, density, variance)
        price(bill, mixed, depth, jobs, attempts, density)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and pricing controls")
    with localcontext() as context:
        context.prec = 60
        study()
