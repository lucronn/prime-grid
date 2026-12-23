"""Trial statuses and an adaptive ternary locator for the 100-million-digit interval."""
from functools import cache
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_ternary import certify
from grid_record_ternary_center import CARRY, D, E, R, sieve_data, FIRST, LAST, WINDOW_TRITS
from grid_run_theta import odd_pairs
from grid_shift_proof import root
from grid_strip_holdout import small_primes
from grid_translate_family import LIMIT, progressions, screen


def layers(x, precision, primes):
    """Visit just the prime-power progressions intersecting the signed interval."""
    for p in primes:
        if p % 8 not in (1, 7):
            continue
        square = int(fmpz(2).sqrtmod(p))
        step = p
        while True:
            assert precision % step == 0
            assert square*square % step == 2
            delta = square*pow(2, E//2, step) % step
            start = x % step
            stride = 2*pow(3, R, step)
            inverse = pow(stride, -1, step)
            pair = tuple(((s*delta-start)*inverse) % step for s in (1, -1))
            if all(FIRST+(t-FIRST) % step > LAST for t in pair):
                break
            yield p, step, pair
            step *= p
            square = (square-(square*square-2)*pow(2*square, -1, step)) % step


def census():
    x, precision = sieve_data()
    primes = list(small_primes(LIMIT))
    events = list(layers(x, precision, primes))
    mass = sum(p.bit_length() for p, _, _ in events)
    print("Active prime powers and small-part bit bound", len(events), mass)
    assert (len(events), mass) == (5023, 72242)
    assert E-32-mass > 332_110_000
    # For the independent checks, project to each prime before constructing N.
    direct = [(p, x % p, pow(2, E, p), 2*pow(3, R, p)) for p in primes]

    def check(j):
        answer = 0
        for p, start, scale, stride in direct:
            if (scale-(start+j*stride)**2) % p:
                continue
            step, count = p*p, 1
            while True:
                assert precision % step == 0
                t = x % step + 2*j*pow(3, R, step)
                if (pow(2, E, step)-t*t) % step:
                    break
                count += 1
                step *= p
            if count % 2:
                return 2
            answer = 1
        return answer

    totals = [[0, 0, 0] for _ in range(3)]
    controls = [0, 0, 0]
    for j in range(12):
        first = FIRST+(j-FIRST) % 12
        count = 1+(LAST-first)//12
        rows = list(progressions(events, first))
        size = 1 << 22
        for begin in range(0, count, size):
            flags = screen(begin, min(count-begin, size), rows)
            for status in range(3):
                totals[j % 3][status] += flags.count(status)
                if begin == 0:
                    index = flags.index(status)
                    assert check(first+12*index) == status
                    controls[status] += 1
    assert sum(sum(a) for a in totals) == LAST-FIRST+1
    assert totals == [[11624939, 814327, 49658534],
                      [11622434, 814234, 49661132],
                      [11622369, 813713, 49661718]]
    assert controls == [12, 12, 12]
    print("By j % 3, no factor / square part / nonsquare part", totals)
    print("Total", [sum(a) for a in zip(*totals)], "checks", controls)
    return totals


def model(totals):
    """Independent replacement-cofactor model from grid_translate_family.md."""
    density = arb(1)
    for p in small_primes(LIMIT):
        if p >= 5:
            density *= 1-arb(1)/p
    low_log = 332_110_000*arb(2).log()
    high_log = (E+1)*arb(2).log()
    epsilon = arb(2)**-100
    low, high = arb(85)/10**9, arb(86)/10**9
    assert (arb(1)/8-3/(160*low_log))/(high_log*(density/24+epsilon)) > low
    for log_n, bound in ((low_log, high), (low_log/2, 3*high)):
        assert (arb(1)/8+3/(160*log_n))/(log_n*(density/24-epsilon)) < bound
    misses = arb(1)
    for count, _, _ in totals:
        misses *= (1+(1-2*low)**count)/2
    survivors, extras, _ = [sum(row) for row in zip(*totals)]
    avoid = (1-high)**extras
    tail = (survivors+extras)*3*high/LIMIT + epsilon
    chance = (1-misses)*avoid-tail
    print("Odd, no square extras, tail, conditional chance",
          *(float(v) for v in (1-misses, avoid, tail, chance)))
    assert chance > arb("0.66084")


def physical_cell(residue, step, x, carry, q_mod_step=0):
    """Return the digit block a identifying N = 1 + Q*a modulo Q*step."""
    return (carry-4*residue*(x+q_mod_step*residue)) % step


@cache
def cost(count):
    """Maximum number of child queries from a parent known to be odd."""
    if count <= 2:
        return count-1
    q, rem = divmod(count, 3)
    return max(1+cost(q+(rem > 0)), 2+cost(q+(rem > 1)))


def locate(first, last, read):
    """An odd parent has at least one odd child. Two queries suffice per split."""
    step = 3
    for label in range(first, min(last+1, first+step)):
        if read(label % step, step):
            break
    else:
        return None
    while label+step <= last:
        if not read(label % (3*step), 3*step):
            label += step
            if label+step <= last and not read(label % (3*step), 3*step):
                label += step
        step *= 3
    return label


def prize_cells():
    x = sieve_data()[0] % (3**WINDOW_TRITS)
    per_group = (LAST-FIRST+1)//3
    assert 3*per_group == LAST-FIRST+1 and 3+cost(per_group) == 35
    assert x == 2016661 and CARRY == 326444158
    cells = [physical_cell(c, 3, x, CARRY) for c in range(3)]
    assert sorted(cells) == [0, 1, 2]
    print("Maximum required reads, first cells by j % 3", 3+cost(per_group), cells)


def scaled():
    tests = selected = primes = witnesses = max_reads = 0
    for e in range(11, 54, 2):
        scale = 1 << e
        radius = isqrt(scale)
        for r in range(2, 18):
            q = 3**r
            if 4*scale >= q**3 or q > 2*radius:
                continue
            x = root(e, q)
            if x % 2 == 0:
                x += q
            first = -((radius+x)//(2*q))
            last = (radius-x)//(2*q)
            if first > last:
                continue
            marks = set()
            proved = set()
            for j in range(first, last+1):
                n = scale-(x+2*q*j)**2
                assert n % 24 == 7 and n % q == 1
                if odd_pairs(n):
                    marks.add(j)
                passes = any(certify(n, r, a) for a in range(2, 32))
                assert passes == bool(fmpz(n).is_prime())
                tests += 1
                if passes:
                    proved.add(j)
                    primes += 1
            calls = 0
            carry, rem = divmod(scale-1-x*x, q)
            assert rem == 0

            def parity(residue, step):
                nonlocal calls
                calls += 1
                cell = physical_cell(residue, step, x, carry, q % step)
                hits = [j for j in marks if (scale-(x+2*q*j)**2) % (q*step) == 1+q*cell]
                assert set(hits) == {j for j in marks if j % step == residue}
                return len(hits) % 2

            chosen = locate(first, last, parity)
            if chosen is not None:
                assert chosen in marks
                selected += 1
                witnesses += chosen in proved
            max_reads = max(max_reads, calls)
    print("Small tests, primes, selections, recovered primes, maximum queries",
          tests, primes, selected, witnesses, max_reads)
    assert (tests, primes, selected, witnesses, max_reads) == (1203, 132, 40, 38, 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 128
    assert fmpz(D).is_prime() and E == 332192859 and R == 104795162
    assert 3**17 < LAST-FIRST+1 < 3**18
    prize_cells()
    scaled()
    model(census())
    print("CPU seconds", round(process_time()-start, 3))
