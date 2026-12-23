"""Verify both wide-prime strike locations and price the added CPU sieve bands."""

from decimal import Decimal as D
from math import ceil
from statistics import median
from subprocess import run
from sys import argv

from flint import fmpz

from prime_near_depth import LN2, SIZE, YEAR, supply, test_seconds
from prime_near_pipeline import (EARLIEST, LAUNCH_CAP, MOMENTS, RESERVE_SECONDS,
                                 available, schedule, secant, success)


RADIX = 2**64


def active(depth, side, size):
    return active_at(2**depth, side, size)


def active_at(boundary, side, size):
    p = boundary+side
    out = []
    while len(out) < size:
        if p % 8 in (1, 7) and fmpz(p).is_prime():
            out.append(p)
        p += 2*side
    return out


def independent_start():
    state = 20261219
    origin = 0
    for i in range(32):
        state = (state*6364136223846793005 + 1) % RADIX
        origin = origin*RADIX + (state >> 8 if i == 0 else state)
    assert 0 <= origin < 2**2040
    return 7*2**2045 + 3 + 6*origin


def pilot(path):
    panels = ((65, -1, 2048), (66, -1, 2048), (64, 1, 1024), (65, 1, 1024))
    return verify_panels(path, 66, [(depth, 2**depth, side, size)
                                    for depth, side, size in panels])


def verify_panels(path, bits, panels):
    start = independent_start()
    rates = []
    count = carry_errors = missing_one = negative = 0
    for label, boundary, side, size in panels:
        primes = active_at(boundary, side, size)
        data = [f"{size} {int(side < 0)}"]
        data.extend(f"{p//RADIX} {p%RADIX}" for p in primes)
        lines = run([path], input="\n".join(data)+"\n", text=True,
                    check=True, capture_output=True).stdout.splitlines()
        assert len(lines) == size+1
        if side < 0:
            times = list(map(D, lines[0].split()))
            assert len(times) == 10
            binary = median(times[::2])
            doubling = median(times[1::2])
            print("panel, binary/doubling us", label, binary, doubling)
            rates.append(min(binary, doubling))
        for p, line in zip(primes, lines[1:]):
            first, second, product = (int(v, 16) for v in line.split())
            assert 0 <= first < p and 0 <= second < p and first != second
            assert (product*(1 << bits)) % p == 1
            a = p-1
            k = -a*a*pow(p, -1, 2**bits) % 2**bits
            truncated = ((a*a % 2**128 + k*p % 2**128) >> bits) % p
            carry_errors += truncated != product
            scale = pow(2, 166094356, p)
            negative += (start+pow(scale, -1, p)) % p > p//2
            for index in (first, second):
                term = (start + 6*index)*scale % p
                assert (term+1)**2 % p == 2
                missing_one += term**2 % p != 2
                count += 1
    assert count == 2*sum(panel[-1] for panel in panels)
    assert missing_one == count and carry_errors and negative
    print("root checks, truncated products, omitted one, large bases",
          count, carry_errors, missing_one, negative)
    print("frozen rate", max(rates))
    return max(rates)


def generation():
    """Space for one residue stream at a time, restarting at the band boundary."""
    bound = D(2)**33
    maximum = ceil(D("1.25506")*bound/bound.ln())
    blocks = ceil(maximum/510)+2*16384+2
    memory = blocks*4096+64*2**20
    assert memory < 4*2**30
    assert 2*(bound/2*D("1e-7")+maximum*D("1e-6")) < 1900
    small, large = 20*LN2, 33*LN2
    ratio = D("1.782")*large*(1+1/(2*large**2))/(D("1.781")*small*(1-1/(2*small**2)))
    visits = ratio.ln()+D(2*maximum)/2**62
    assert visits < D(".51")
    assert D("7.932")+D(".51")*23 < 20
    for p in (2**32+15, 2**33-9, 2**33-1):
        assert ((p >> 1) << 1)+1 == p and p >> 1 < 2**32
        for r in (1, 7):
            for depth in (65, 66):
                start = 2**(depth-4)
                first = (p*p-1)//8
                if r == 7:
                    first += ((6*p % 8)*p-6)//8
                if first < start:
                    first += (start-first+p-1)//p*p
                assert (8*first+r) % p == 0
                assert 8*(first-p)+r < max(8*start, p*p) <= 8*first+r
                for offset in (0, 1, 2**20-1):
                    assert 0 < (offset+p)//2**20 <= 8192
    print("base count, blocks, bytes, queued per position",
          maximum, blocks, memory, round(visits, 9))


def publication(moments, rate, generation_ns):
    ready = available(SIZE, LAUNCH_CAP, 10, D("1.03027344"))
    for depth in (65, 66):
        previous = moments[depth-1]
        earlier_lower = 2*previous[2]-previous[3]
        active = moments[depth][3]-earlier_lower
        roots = active*rate/D(10**6)
        odd = 2**(depth-2)
        strikes = D(50)*(6*SIZE+2*active)/10**9
        ready[depth] = (ready[depth-1]+3600+60+strikes+roots
                        +D(generation_ns)*odd/10**9)
    return ready


def first_day(ready, moments, depth, linear, mode):
    """Check both neighbors of the half-odds crossing under a fixed launch rule."""
    primary, replay = test_seconds(linear)
    step = primary+1
    fixed = RESERVE_SECONDS+replay+1

    def plan(day):
        end = day*86400-fixed
        number = min(LAUNCH_CAP, int((end-ready[EARLIEST])//step))
        slots = schedule(ready, depth, step, end, number)
        if not slots.get(depth):
            return D(0), number, 0
        if mode == "secant":
            floor = secant(SIZE, slots, depth, True, moments=moments)[0]
        else:
            floor = success(SIZE, slots, depth, lower_rate=(mode == "low"), moments=moments)[0]
        return floor, number, slots[depth]

    start = fixed+ready[EARLIEST]
    lo = int((start+1_800_000*step)//86400)
    hi = ceil((start+LAUNCH_CAP*step)/86400)
    assert plan(lo)[0] < D(".5") <= plan(hi)[0]
    while hi-lo > 1:
        mid = (hi+lo)//2
        if plan(mid)[0] >= D(".5"):
            hi = mid
        else:
            lo = mid
    previous = plan(hi-1)[0]
    floor, number, deep = plan(hi)
    assert previous < D(".5") <= floor and deep > 0
    print("depth, linear ms, mode, days, years, tests, early, adjacent floors",
          depth, linear*1000, mode, hi, round(hi*D(86400)/YEAR, 5), number,
          number-deep, round(previous, 12), round(floor, 12))
    return hi


def price(rate):
    generation()
    moments = {**MOMENTS, 65: supply(65), 66: supply(66)}
    for j in (65, 66):
        trials, risk, _, _, low, high = moments[j]
        lower = low-D("3e-18")
        upper = high+D("3e-18")
        assert SIZE*lower-LAUNCH_CAP > 846335
        assert D(68000000)/(SIZE*lower-LAUNCH_CAP)**2 < D(".000095")
        full = D(2**2045//6)/D(2**2038)
        print("depth, trial counts, risk, scan mean range, full band in units of 2^2038", j,
              trials, round(risk, 9), round(SIZE*lower, 3), round(SIZE*upper, 3),
              round(full*lower, 8), round(full*upper, 8))
    ready = publication(moments, rate, 20)
    print("screen years", [round(ready[j]/YEAR, 5) for j in (64, 65, 66)])
    assert ready[64] > YEAR
    for linear in (D(0), D(".001")):
        base = first_day(ready, moments, 64, linear, "central")
        assert base == (52386093 if not linear else 60197975)
        central = {depth: first_day(ready, moments, depth, linear, "central")
                   for depth in (65, 66)}
        best = min(central, key=central.get)
        assert central[best] < base
        print("best and years saved", best, round((base-central[best])*D(86400)/YEAR, 5))
        first_day(ready, moments, best, linear, "secant")
        first_day(ready, moments, best, linear, "low")
        for ns, factor in ((10, 1), (50, 1), (20, 2)):
            stress = publication(moments, rate*factor, ns)
            print("new-band ns, root factor, sieve years", ns, factor, round(stress[best]/YEAR, 5))
            first_day(stress, moments, best, linear, "central")


if __name__ == "__main__":
    if len(argv) == 3 and argv[1] == "--rate":
        price(D(argv[2]))
    elif len(argv) == 2:
        price(pilot(argv[1]))
    else:
        raise SystemExit("pass a compiled prime_near_wide path or --rate MICROSECONDS")
