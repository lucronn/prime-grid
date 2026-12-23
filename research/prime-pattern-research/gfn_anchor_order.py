"""Test signed exposure and price the cheapest survivors in sixteen fixed cost bands."""

from array import array
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
from itertools import accumulate, product
from math import ceil
from random import Random
from struct import pack

import gmpy2 as mp
import numpy as np
from flint import arb, ctx, fmpz

import gfn_anchor_grid as grid
from gfn_aligned_price import EARLY, PLAIN, PRICES, TARGETS, YEAR, carry
from gfn_strided_mask import STOP
from structure import progression_primes


DRAWS = 655360
RISK = D("1e-10")
ENDS = tuple(i*grid.LIVE//16 for i in range(17))
OFFSET = 23
MASK = (1 << OFFSET)-1
EXCESS = 2*grid.SIZE*802
PRIME_SHA = "f92e46cac46a5f7561f03b4789899f6680fd417b3dc76ae52914058b0cc95383"
RANK_SHA = "f6629cd0f9084bd5e2a62ec35d05e78cfbcb7ac139e7f51bb7e6d50daea802f1"
ORDER_SHA = ("38aecbdbe7d3aeae0fc4547ecf22b59ecc9f303cb88ad006a30f31a18e9b4c02",
             "8ec7aa611d5beea8b91c321f2723fe4d829673191d3d43d5ef1b724befd64d7d")
SIGN_SHA = ("3aad75cdba2403fbce37cb9a00f6051b5688d639570bd565cf0759a61eda831a",
            "1c2de2126c8beb9811cf001f275913cd7cb33292fe290425181b40055455216c")


def sample():
    rng = Random(20261221563)
    primes = array("Q")
    kept = 0
    for _ in range(DRAWS):
        start = 1 << rng.randrange(10, 60)
        k = rng.randrange(start, 2*start)
        if k >= STOP or rng.randrange(k) >= start:
            continue
        kept += 1
        q = (k << 22)+1
        if mp.powmod(2, k << 21, q) == 1 and fmpz(q).is_prime():
            primes.append(k)
    ranks = np.empty((len(primes), 2, 16), dtype="<u4")
    select = Random(20261221564)
    for row in ranks:
        for price in row:
            for i in range(16):
                price[i] = select.randrange(ENDS[i], ENDS[i+1])
    assert sha256(primes).hexdigest() == PRIME_SHA and sha256(ranks).hexdigest() == RANK_SHA
    print("Draws, kept, primes, distinct, k and rank SHA", DRAWS, kept, len(primes),
          len(set(primes)), PRIME_SHA, RANK_SHA)
    return primes, ranks


def sort_prices(caps, bitmap, mix, plain):
    """Use the low 23 bits of each word as a stable row-major tie breaker."""
    rates = []
    for side in caps:
        rates.append(np.asarray([ceil((mix*m+plain*t)/1000) for m, t, _ in side], dtype=np.int64))
    x, y = rates
    assert grid.SIZE**2 <= 1 << OFFSET and max(x)+max(y) < 1 << (63-OFFSET)
    data = np.empty(grid.LIVE, dtype="<i8")
    cursor = 0
    for i, row in enumerate(bitmap):
        cols, = np.nonzero(row)
        data[cursor:cursor+len(cols)] = ((x[i]+y[cols]) << OFFSET)+grid.SIZE*i+cols
        cursor += len(cols)
    assert cursor == grid.LIVE
    data.sort()
    common = PLAIN*plain/1000
    costs = [int(data[end-1] >> OFFSET)+common for end in ENDS[1:]]
    assert all(a < b for a, b in zip(costs, costs[1:]))
    print("Axis seconds at upper edges", [int(c-common) for c in costs], "common", common)
    return data, costs


def check_strata(primes, ranks, order, left, right):
    cells = (order[ranks]&MASK).tolist()
    stream = sha256()
    counts = [0]*16
    for row, (k, indices) in enumerate(zip(primes, cells, strict=True)):
        q = 1+(k << 22)
        target = 1-2*(k&1)
        flags = 0
        for i, index in enumerate(indices):
            a, b = divmod(index, grid.SIZE)
            base = grid.SHIFT*left[a][0]*right[b][0]
            symbol = int(mp.jacobi(base, q))
            assert symbol in (-1, 1)
            if row < 64:
                assert pow(base, (q-1)//2, q) == symbol % q
                assert pow(base, grid.N, q) != q-1 or symbol == target
            if symbol == target:
                counts[i] += 1
                flags |= 1 << i
        stream.update(pack("<H", flags))
    print("Sign counts and mask SHA", counts, stream.hexdigest())
    worst = arb(max(counts))/DRAWS
    limit = arb(207)/10000
    assert worst < limit
    divergence = worst*(worst/limit).log()+(1-worst)*((1-worst)/(1-limit)).log()
    exponent = DRAWS*divergence
    floor = (-(50*limit+arb(1)/2046)).exp()
    bits = 81+(arb(5)/4).log()/arb(2).log()
    assert exponent > 28 and 32*(-arb(28)).exp() < arb("1e-10")
    assert floor > 9*32/(10*bits)
    print("KL exponent, derived and retained floors", exponent.str(14), floor.str(14),
          (9*32/(10*bits)).str(14))
    return stream.hexdigest()


def controls():
    # Brute force the packing inequality including shortages and empty bands.
    checked = 0
    for available in product(range(4), repeat=3):
        counts = list(accumulate(available))
        prices = (7, 11, 18)
        items = [p for p, n in zip(prices, available) for _ in range(n)]
        for n in range(1, 10):
            for alpha in (D(".2"), D(".5"), D(".9")):
                targets = [min(n, alpha*c) for c in (3, 6)]
                bill = prices[0]*n
                loss = 0
                for i, target in enumerate(targets):
                    gap = prices[i+1]-prices[i]
                    bill += gap*(n-target)
                    loss += gap*max(0, target-counts[i])
                done = sum(cost <= bill for cost in accumulate(items[:n]))
                assert n-done <= max(0, n-counts[-1])+ceil(loss/prices[0])
                checked += 1
    print("Small packing cases", checked)


def budget(costs, alpha, jobs):
    amount = jobs*costs[0]
    lost = D(1)
    for i in range(1, 16):
        count = ENDS[i]
        variance = D(count)/4+D(EXCESS)/1023
        gap = costs[i]-costs[i-1]
        amount += gap*(jobs-min(jobs, alpha*count))
        lost += gap*variance.sqrt()/(2*costs[0])
    return amount.to_integral_value(rounding=ROUND_CEILING), lost


def reprice(costs, caps, bill, variance, name, mix, plain):
    bits = D(81)+D("1.25").ln()/D(2).ln()
    alpha = D(".90")*32/bits
    screen = EARLY+D(STOP-2**48)*D(".278581776")*D("1.25")/(1 << 22)/YEAR
    ratio = D(8_834_664_192)/9_077_750_272
    for density, (_, early, slow) in TARGETS.items():
        old = early if name == "earlier" else slow
        trial, loss = budget(costs, alpha, 1_608_887)
        print("Trial seconds, extra missing jobs", trial, round(loss, 9))
        jobs, retries = grid.quota(bits, density, variance, packing_loss=loss, sampling_risk=RISK)
        main, updated = budget(costs, alpha, jobs)
        assert loss == updated
        fixed = (jobs*bill.overhead+retries*bill.retry+bill.fixed+4*86400)/YEAR
        phases = (main+D("1.05")*retries*carry.SPAN*max(mix, plain)/1000)/YEAR
        price = phases+fixed+screen
        proxy = ratio*phases+fixed+screen
        with redirect_stdout(None):
            n, attempts = grid.quota(bits, density, variance)
        m, t = grid.charge(caps, n, mix, plain)
        baseline = (n*bill.overhead+attempts*bill.retry+bill.fixed+3*86400)/YEAR+screen
        baseline += (m*mix+t*plain+D("1.05")*attempts*carry.SPAN*max(mix, plain))/(1000*YEAR)
        assert baseline-price > 20
        print(name, density, "main seconds, phases, fixed, screen", main,
              *(round(v, 9) for v in (phases, fixed, screen)))
        print("Heavy, ordered, saved, %, speedup", *(round(v, 9) for v in
              (baseline, price, baseline-price, 100*(1-price/baseline), baseline/price)))
        print("Break-even %, proxy, saving vs prior, %, prior/proxy, screen ceiling",
              *(round(v, 9) for v in (100*(price-old)/phases, proxy, old-proxy,
                                        100*(1-proxy/old), old/proxy, 1+(old-proxy)/screen)))


def study():
    ctx.prec = 160
    controls()
    left, right = grid.axes()
    with redirect_stdout(None):
        bitmap = grid.shallow(left, right, progression_primes(2*grid.N, 2**32-1))
        variance = grid.variance_bound(left, right, carry)
        caps, bill = grid.proof_cost(left, right, bitmap)
    assert variance == D(grid.LIVE)/4+D(EXCESS)/1023
    primes, ranks = sample()
    menus = []
    for index, (_, mix, plain) in enumerate(PRICES):
        order, costs = sort_prices(caps, bitmap, mix, plain)
        assert sha256(order).hexdigest() == ORDER_SHA[index]
        print("Ordered SHA", ORDER_SHA[index])
        digest = check_strata(primes, ranks[:, index], order, left, right)
        assert digest == SIGN_SHA[index]
        menus.append(costs)
        del order
    for costs, tariff in zip(menus, PRICES, strict=True):
        reprice(costs, caps, bill, variance, *tariff)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sampling and price checks")
    with localcontext() as context:
        context.prec = 60
        study()
