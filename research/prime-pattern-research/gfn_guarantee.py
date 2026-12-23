"""Fault-model controls, T4 operation prices and a conservative retry sensitivity."""

from contextlib import redirect_stdout
from decimal import Decimal
from itertools import product
from math import factorial, floor, log, log1p, sqrt

from gfn_bases import archived_rates
from gfn_checks import SPAN, lengths, span_cost
from gfn_product import measurements
from gfn_stream import BLOCK
from gfn_t4 import inspect_run, supervisor
from mersenne_direct_checks import plan
from mersenne_guarded_replay import RACE


TRIAL = "0dd9cb74464e466892f5a16c3584cf16"
JOBS = 1_696_609
MIXED = 110_894_726
PLAIN = 222_298_111


def exceptional():
    """Order-seven error component inside the units modulo 14^2+1."""
    p = 197
    g = 36
    assert pow(g, 7, p) == 1 and g != 1
    for b in (2048, 2050):
        states = [3]
        good = 3
        for bits, error in zip((1, 2, 1), (g**4, g**2, g)):
            good = pow(good, 1 << b, p)*3**bits % p
            states.append(pow(states[-1], 1 << b, p)*3**bits*error % p)
        failures = []
        for k in range(5):
            z = 1 << k
            acc = pow(states[1], z, p)*states[2] % p
            correction = z*z+2*z+1
            rhs = pow(states[0], 1 << (b+2*k), p)*pow(3, correction, p)
            rhs = rhs*pow(acc, (1 << b)-z, p) % p
            if rhs != states[3]:
                failures.append(k)
        print("Order seven", b, "true", good, "received", states[-1], "failed", failures)
        assert failures == [2] and (good == states[-1]) == (b == 2050)


def controls():
    """Enumerate in small additive cyclic groups, including even orders."""
    tested = wrong = 0
    for r in range(2, 6):
        assert BLOCK >= r and BLOCK % r != r-1
        for order in (3, 4, 5, 7, 8):
            for positions in (range(r), range(1, r+1), [2*j for j in range(r)]):
                matrix = [[pow(2, j*k, order) for j in positions]
                          for k in [BLOCK, *range(2*r-1)]]
                for errors in product(range(order), repeat=r):
                    tested += 1
                    if sum(x*y for x, y in zip(errors, matrix[0])) % order == 0:
                        continue
                    wrong += 1
                    failed = sum(sum(x*y for x, y in zip(errors, row)) % order != 0
                                 for row in matrix[1:])
                    count = sum(x != 0 for x in errors)
                    assert failed >= max(2, r-count+1)
    print("Cyclic cases, wrong endpoints", tested, wrong)
    subsets = 0
    exceptions = []
    for r in range(2, 7):
        b = 3276 if r == 6 else BLOCK
        for f in range(1, r+1):
            for lost in range(1 << (2*r-1)):
                if f+lost.bit_count() > r:
                    continue
                subsets += 1
                assert lost & ((1 << r)-1) != (1 << r)-1
                intact = bin(lost)[2:].zfill(2*r-1)[::-1]
                if "0"*f in intact:
                    continue
                assert intact[:2*f-1] == "0"*(f-1)+"1"+"0"*(f-1)
                assert b % f != f-1
                exceptions.append((r, f, tuple(i for i, x in enumerate(intact) if x == "1")))
    assert exceptions == [(6, 3, (2, 5, 8)), (6, 4, (3, 7))]
    print("Mixed budget row subsets, central cases", subsets, exceptions)
    for block in (2048, BLOCK, 3276):
        # A final interval of only one transition cannot use the product checks.
        for tail in range(block+2):
            sizes = list(lengths(2*SPAN+tail, block))
            assert sum(sizes) == 2*SPAN+tail and block < min(sizes) <= max(sizes) <= SPAN


def costs(block, rows, direct_rows, prices):
    square, multiply, widen, compare = prices
    steps = squares = products = conversions = checks = 0
    for size in lengths(MIXED+PLAIN, block):
        s, m, _ = span_cost(size, steps < MIXED, block, rows, direct_rows)
        squares += s
        products += m
        conversions += (size-1)//block+2
        checks += rows+1
        steps += size
    assert steps == MIXED+PLAIN
    seconds = (squares*square+products*multiply+conversions*widen+checks*compare)/1000 + 3180
    return squares, products, seconds


def cap(block, rows, direct_rows, mixed, prices):
    """Upper operation price on any interval of at most SPAN steps."""
    square, multiply, widen, compare = prices
    n = (SPAN-1)//block
    price = (n+2)*widen + (rows+1)*compare + multiply
    for k in range(rows):
        price += (n-1)*(k*square+multiply)
        shift = block+k*n
        if k < direct_rows:
            # plan minimizes 2*extra+3*products, nondecreasing with shift.
            _, s, m = plan(block, k, shift)
            weight = 2*(s-block+1)+3*m
            price += (block-1)*square+weight*max(square/2, multiply/3)
        else:
            price += (k+shift)*square+2*multiply
        if mixed:
            price += (shift+n.bit_length())*square+multiply
    return 10+price/1000


def thresholds(block, r, primary, prices):
    """Each extra attempt includes a full setup fee. The allowance is shared by all jobs."""
    rows = 2*r-1
    square, multiply, widen, compare = prices
    def full_interval(mixed):
        s, m, _ = span_cost(SPAN, mixed, block, rows, r)
        conversions = (SPAN-1)//block+2
        return 10+(s*square+m*multiply+conversions*widen+(rows+1)*compare)/1000

    # At least 316 intervals are exactly SPAN long after any rebalancing.
    # Only the last two need the envelope for an unknown initial gap.
    assert 316*SPAN+block < 332_192_805 <= MIXED+PLAIN < 318*SPAN
    assert 105*SPAN < MIXED < 106*SPAN
    mixed_price = full_interval(True)
    plain_price = full_interval(False)
    tail_cap = cap(block, rows, r, False, prices)
    assert plain_price <= tail_cap
    bill = 106*mixed_price + 210*plain_price + 2*tail_cap
    max_check = max(mixed_price, tail_cap)
    retry_cost = SPAN*max(map(float, archived_rates()["paired"])) + max_check + 4624
    retries = floor((primary/10-bill)*JOBS/retry_cost)
    assert retries > 0
    attempts = JOBS*318+retries
    delta = .0005
    def overload(tolerated):
        return (delta*factorial(tolerated+1)/attempts)**(1/(tolerated+1))

    rate = (retries+1)/attempts-sqrt(log(1/delta)/(2*attempts))
    assert 0 < rate < 1
    exhaustion = -log1p(-rate)
    print("Envelope", r, "cap s", round(bill, 3), "retry s", round(retry_cost, 3),
          "extra attempts", retries, "incident bounds", overload(r), exhaustion,
          "limiting mean", min(overload(r), exhaustion),
          "two errors per incident", min(overload(r//2), exhaustion))
    return bill


def price():
    runner = supervisor()
    folder = runner.latest(RACE/"cuda-gfn-product", TRIAL)
    with redirect_stdout(None):
        report = inspect_run(folder, runner)
        rates = measurements(report["trial"])
    prices = tuple(map(float, rates[2:]))
    mixed, plain = archived_rates()["paired"]
    assert mixed*1000 >= rates[0] and plain*1000 >= rates[1]
    primary = float(Decimal(MIXED)*mixed+Decimal(PLAIN)*plain)
    assert round(costs(2048, 3, 2, prices)[2], 6) == 35027.345055
    for block, r in product((BLOCK, 3276), range(2, 7)):
        rows = 2*r-1
        assert block % r != r-1
        s, m, work = costs(block, rows, 2, prices)
        print("One damaged row", block, r, s, m, round(work, 6), 100*work/primary)
        if r <= 5 or block == 3276:
            s, m, work = costs(block, rows, r, prices)
            print("Combined", block, r, s, m, round(work, 6), 100*work/primary)
            assert work <= thresholds(block, r, primary, prices) < primary/10


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run controls with assertions enabled")
    exceptional()
    controls()
    price()
