"""Small ordered-divisor controls and conditional one-proof prices for smooth GFNs."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import comb, prod

import gfn_clipped_pool as pool
import gfn_phase_transfer as phase
import gfn_symmetric_budget as budget
import gfn_symmetric_carry as carry
from gfn_bases import DEBIT, FLOOR, YEAR, archived_rates
from structure import primes_through


CAP = carry.HEIGHT // 40
ARITIES = tuple(primes_through(23))
ELL = 12289
POWERS = (1, 6240, 6048)
LIMIT = 80_000
RETRIES = 8
GROSS = FLOOR+2*DEBIT+carry.grid.DEBIT


def ternary_character():
    assert ELL == 3*4096+1 and ELL in primes_through(ELL)
    assert tuple(pow(2, j*4096, ELL) for j in range(3)) == POWERS
    codes = {value: code for code, value in enumerate(POWERS)}
    table = [codes.get(pow(i, 4096, ELL)) for i in range(ELL)]
    values = Counter()
    for b in range(ELL):
        power = pow(b, carry.L, ELL)
        values[power, table[(power+1) % ELL]] += 1
    assert values == {(0, 0): 1, (1, 1): 4096, (6240, 2): 4096, (6048, 1): 4096}
    print("Base power and total character", values)
    return table


def arithmetic():
    # Form the pair counts by convolution. Sum over all possible last coordinates.
    primes = set(primes_through(LIMIT))
    pairs = [0]*(LIMIT+1)
    triples = [0]*(LIMIT+1)
    weighted = [0]*(LIMIT+1)
    character = ternary_character()
    for a in range(1, LIMIT+1):
        for n in range(a, LIMIT+1, a):
            pairs[n] += 1
    for c in range(1, LIMIT+1):
        weight = character[c % ELL] or 0
        for ab in range(1, LIMIT//c+1):
            triples[ab*c] += pairs[ab]
            weighted[ab*c] += pairs[ab]*weight

    square, cube = set(), set()
    for p in sorted(primes):
        if p*p > LIMIT:
            break
        square.update(range(p*p, LIMIT+1, p*p))
        cube.update(range(p**3, LIMIT+1, p**3))
    rows = list(range(40_001, LIMIT+1, 12))
    assert all(n % 12 == 5 for n in rows)
    positives = primes.intersection(rows)
    masks = Counter()
    examples = {}
    checked = 0
    for n in rows:
        binary = pairs[n] % 4 == 2
        ternary = triples[n] % 9 == 3
        code = character[n % ELL]
        if code:
            assert triples[n] % 3 == 0
            assert weighted[n] % 3 == (triples[n]//3)*code % 3
            assert (weighted[n] % 3 == code) == ternary
            checked += 1
        if n in positives:
            assert binary and ternary
        else:
            assert not binary or n in square
            assert not ternary or n in cube
            examples.setdefault((binary, ternary), n)
            masks[binary, ternary] += 1
    print("Panel, primes, character checks, composite masks, first", len(rows), len(positives),
          checked, masks, examples)
    for title, passing in (("binary", {(True, True), (True, False)}),
                           ("ternary", {(True, True), (False, True)}),
                           ("joint", {(True, True)})):
        selected = len(positives)+sum(masks[key] for key in passing)
        print(title, "selected, random expected primes, enrichment", selected,
              selected*len(positives)/len(rows), len(rows)/selected)
    # A joint pass at 5 times the sixth power of 7, outside the measured interval.
    assert 5*7**6 % 12 == 5 and passes((1, 6), (2, 3))


def local(e, r):
    k, t = divmod(e, r)
    return not t or (k+1-t) % r == 0


def passes(exponents, arities):
    return all(prod(comb(e+r-1, r-1) for e in exponents) % (r*r) == r for r in arities)


def exponents():
    assert CAP == 8_329_820
    for r in ARITIES:
        for e in range(2*r*r):
            value = comb(e+r-1, r-1)
            k, t = divmod(e, r)
            if t:
                assert (value*t-r*(k+1)) % (r*r) == 0
            else:
                assert value % r == 1
    # Sieve in short periods. Each subsequent stage filters the remaining exponents.
    chosen = [r for r in ARITIES if r != 3]
    period = prod(r*r for r in chosen[:3])
    residues = [e for e in range(period) if all(local(e, r) for r in chosen[:3])]
    candidates = (e for start in range(0, CAP+1, period) for rem in residues
                  if 0 < (e := start+rem) <= CAP)
    for r in chosen[3:]:
        candidates = [e for e in candidates if local(e, r)]
    assert candidates[0] == 1
    print("Local survivors omitting three", candidates)
    print("Full prefix", [e for e in candidates if local(e, 3)])
    owners = [e for e in candidates if e % 5]
    assert owners == [1, 7_590_044]
    assert min(e for e in candidates if e > 1 and e % 2) == 1_610_345
    assert owners[-1]+1_610_345 > CAP
    assert all(any(e % r for r in chosen) for e in candidates)
    witnesses = {2: (238051, 4301115), 5: (753008, 1174173), 7: (1654905, 2124694),
                 11: (3883438, 3900225), 13: (2266880, 4314957), 17: (1737645, 3085588),
                 19: (1139765, 1647282), 23: (1501500, 3498413)}
    for omitted, pair in witnesses.items():
        assert sum(pair) <= CAP
        assert passes(pair, [r for r in ARITIES if r != omitted])
        assert not passes(pair, [omitted])
    print("Verified omission witnesses", len(witnesses))


def two_tests():
    p, q = 4091, 4093
    assert {p, q} <= set(primes_through(q))
    assert CAP < p*p < p*q
    assert (p+1)*(q+1)//2 > CAP
    multiplier = -pow(q+1, -1, p) % p
    first = 1+(q+1)*multiplier
    assert first == 11_164_339 and first % p == 0 and first > CAP
    print("Two arities, first shared nontrivial owner, first separated q-owner",
          p, q, 1+(p+1)*(q+1)//2, first)


def retry_risk():
    chance = D(".006204")
    assert 1-(-pool.ONE).exp() < chance

    def overflow(extra):
        n = 318+extra
        return 1-sum(comb(n, j)*chance**j*(1-chance)**(n-j) for j in range(extra+1))

    other = (318+RETRIES)*(max(pool.ONE**3/6, pool.TWO**2/2)+chance**8)
    assert max(overflow(RETRIES), other) < pool.RISK < overflow(RETRIES-1)
    print("Retry overflow, overload or run", float(overflow(RETRIES)), float(other))


def pricing():
    with redirect_stdout(None):
        initial, retry, _, _, old, _, terminal = carry.prices()
        previous = max(archived_rates()["paired"])
    replay = carry.replay
    cases = ((budget.MIXED, budget.PLAIN, budget.BOUNDARY),
             (phase.M, phase.P, phase.UPDATED), (phase.ADVERSE, phase.P, phase.UPDATED))

    def cost(extra, mixed, plain, boundary):
        active = carry.MIXED-extra*carry.L
        steps = carry.MIXED+carry.PLAIN
        primary = initial-old+318*boundary+active*mixed+(steps-active)*plain
        units = replay.ROWS+(active+replay.WIDTH-1)//replay.WIDTH
        confirm = 8225+D("1.10")*(steps*replay.SQUARE+units*replay.PRODUCT+3*terminal)
        adjustment = 0 if boundary == budget.BOUNDARY else carry.SPAN*(max(mixed, plain)-previous)
        repeat = retry+D("1.05")*(boundary+adjustment)
        return 10800+primary+confirm+RETRIES*repeat

    retry_risk()
    assert GROSS == D(".504091771761")
    square = 1/(D(2)**24*(2**16-1))
    print("Per row, square and cube debits", float(square), float(square**2/2))
    for shift, shallow, count, extra, minor in (
            (1, 4_707_852, 3_814_565, [0], 256),
            (4, 4_590_366, 3_717_087, range(3, 10), 225)):
        print("Shift, aggregate square bound, pair error", shift, float(square*count), minor/65535)
        for case in cases:
            bill, at = max((cost(a, *case), a) for a in extra)
            print("Max extra, one proof bill, spare seconds/row", at, round(bill, 5),
                  round((YEAR-bill)/count, 8))
        for rate in (D(1), D(".99"), D(".99")*32*shallow/(40*count)):
            p = D("1.781072417990198")*40*rate/carry.HEIGHT
            gross = 1-(1-p)**count
            need = GROSS+count*square+D(minor)/65535
            quota = int(((1-need).ln()/(1-p).ln()).to_integral_value(rounding="ROUND_CEILING"))
            assert 1-(1-p)**(quota-1) < need <= 1-(1-p)**quota <= gross
            second = count*p-comb(count, 2)*p*p
            fourth = second+comb(count, 3)*p**3-comb(count, 4)*p**4
            assert second < GROSS < need < fourth
            print("Rate, gross, conservative net, prefix, pair and fourth",
                  round(rate, 8), round(gross, 10), round(gross-need+D(".5"), 10),
                  quota, round(second, 9), round(fourth, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all congruence and budget checks")
    with localcontext() as context:
        context.prec = 60
        arithmetic()
        exponents()
        two_tests()
        pricing()
