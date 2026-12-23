"""Reciprocal-line publication costs with decoupled direct-prime cutoffs."""

from collections import Counter
from decimal import Decimal as D
from functools import lru_cache
from math import ceil, gcd, isqrt, log

from prime_near_compact_queue import direct_sieve, pack, unpack
from prime_near_precision import Stage
import prime_norm_window_reciprocal as direct

STREAMS = 5760
WHEEL = 30030
BUCKET = 2**16
COUNT = 657_140_754
ROOT = 14_446_490_412
OLD = (2**23, 2**23, 2**18)
LARGE = (2**24, 2**26, 2**18)
SHORT = (2**25, 2**27, 221184)
BOUNDARY = [(size*2**20, size*2**22, 2**18) for size in (20, 22)]
CONFIGS = (OLD, LARGE, SHORT)
START = 2**58


def capacity(config):
    flags, limit, ring = config
    lower = int(limit/log(limit))
    upper = ceil(limit*(1+1.5/log(limit))/log(limit))
    blocks = (COUNT-lower+83)//84+ring+2
    return 512*blocks+112*2**20+384*2**10+flags+8*upper


def physical():
    assert isqrt(direct.LAST) <= ROOT
    horizon = (ROOT+BUCKET-1)//BUCKET
    for config in (*CONFIGS, *BOUNDARY):
        flags, limit, ring = config
        assert horizon < ring and limit+flags < 2**32
        assert limit**2 < START and flags % BUCKET == 0
        assert capacity(config) < 2**32
        assert ROOT*5e-8+COUNT*1e-6 < 1800
        assert 8*(ROOT//30)+7 < 2**32
        print("memory", config, capacity(config), "spare", 2**32-capacity(config))
    assert capacity((2**25, 2**27, 2**18)) > 2**32
    assert capacity((24*2**20, 96*2**20, 2**18)) > 2**32
    assert horizon > 2**17
    print("horizon", horizon)


def stream(low, high, wheel, residue, bases, ring, counts, stale=False):
    width, direct_limit, bucket = 16, 64, 8
    if isqrt(high-1) > bucket*(ring-1):
        raise ValueError("short ring")
    start = (low-residue+wheel-1)//wheel
    stop = (high-residue+wheel-1)//wheel
    queues = [[] for _ in range(ring)]
    table = {}
    pending = []
    for p in bases:
        if wheel % p == 0 or p*p >= high:
            continue
        lower = max(start, (p*p-residue+wheel-1)//wheel)
        first = lower+(-residue*pow(wheel, -1, p)-lower) % p
        assert (wheel*first+residue) % p == 0
        if p <= direct_limit:
            # Activate at the first segment that can contain p squared.
            table[p] = (lower-start, first-start)
        else:
            pending.append((lower-start, first-start, p))

    def push(p, position, now):
        if position >= stop-start:
            return
        due, within = divmod(position, bucket)
        assert now <= due < now+ring
        counts["wrap"] += due//ring > now//ring
        queues[due % ring].append(pack(p, within))

    result = bytearray()
    cursor = 0
    for base in range(0, stop-start, width):
        size = min(width, stop-start-base)
        flags = bytearray([1])*size
        if base == start == 0 and residue == 1:
            flags[0] = 0
        for p, (activation, pos) in table.items():
            if activation >= base+size:
                continue
            if activation >= base:
                pos -= base
            skip = pos >= size
            counts["skip"] += skip
            while pos < size:
                flags[pos] = 0
                pos += p
                counts["large mark"] += p > width
            if not stale or not skip:
                pos -= size
            table[p] = (-1, pos)
        for offset in range(0, size, bucket):
            tick = (base+offset)//bucket
            while cursor < len(pending) and pending[cursor][0] < base+offset+bucket:
                activation, first, p = pending[cursor]
                assert base+offset <= activation <= first < activation+p
                counts["delayed"] += first >= base+offset+bucket
                push(p, first, tick)
                cursor += 1
            due = queues[tick % ring]
            while due:
                p, within = unpack(due.pop())
                flags[offset+within] = 0
                push(p, base+offset+within+p, tick)
                counts["queued"] += 1
        counts["partial"] += size < width
        result.extend(flags)
    assert not any(queues)
    return result


def replay():
    cuts = (0, 16381, 131077, 401137, 870911)
    control = direct_sieve(cuts[-1])
    bases = [p for p in range(2, isqrt(cuts[-1]-1)+1)
             if all(p % i for i in range(2, isqrt(p)+1))]
    counts = Counter()
    for wheel, ring in ((30, 128), (210, 144)):
        for low, high in zip(cuts, cuts[1:]):
            for residue in range(1, wheel):
                if gcd(residue, wheel) != 1:
                    continue
                first = low+(residue-low) % wheel
                truth = control[first:high:wheel]
                observed = stream(low, high, wheel, residue, bases, ring, counts)
                assert observed == truth
                bad = stream(low, high, wheel, residue, bases, ring, Counter(), True)
                counts["stale errors"] += sum(x != y for x, y in zip(bad, truth))
                counts["positions"] += len(observed)
                counts["primes"] += sum(observed)
    assert min(counts.values()) > 0
    try:
        stream(0, cuts[-1], 210, 1, bases, 64, Counter())
    except ValueError:
        counts["short ring"] += 1
    assert counts["short ring"]
    print("checks", counts)


@lru_cache(None)
def components(config, cutoff=direct.LAST, width=2**52):
    flags, limit, ring = config
    assert width >= 2**52 and START < cutoff <= direct.LAST
    length = width//WHEEL
    s, t = log(limit), log(cutoff)/2
    upper = ceil(limit*(1+1.5/s)/s)
    marks = log(1.782*(s+.5/s)*STREAMS/WHEEL)+upper/length
    queued = log(1.782*(t+.5/t)/(1.781*(s-.5/s)))+COUNT/length
    emit = 2*width/(length*STREAMS*log(width/WHEEL))
    visits = upper*(1/flags+1/length)
    assert min(marks, queued, emit, visits) > 0
    base = 3+5*emit+(40+2*(ring != 2**18))*queued+10000*(1/BUCKET+1/length)
    scale = (length+1)*STREAMS/width
    return scale*base, scale*8*visits, scale*1.5*marks


def rate(config, multiplier=1, band=None):
    beta, records, marks = components(config, *band) if band else components(config)
    if multiplier == "tiled":
        flags = config[0]
        repeats = (flags-1)//2**22
        width = band[1]
        length = width//WHEEL
        scale = (length+1)*STREAMS/width
        visits = 82025*repeats*(1/flags+1/length)
        return ceil(10*(beta+records+marks+scale*8*visits+1e-10))
    if multiplier == "pilot":
        mark_ns = {OLD: .90, LARGE: 1.10, SHORT: 3.25}[config]
        return ceil(10*(beta+records+marks*mark_ns/1.5+1e-10))
    return ceil(10*(beta+multiplier*(records+marks)+1e-10))


def releases(base, config, multiplier, adaptive, frozen=None):
    previous = 0
    saved = 0
    out = []
    rates = Counter()
    for stage in base:
        if stage.cutoff > START:
            width = stage.cutoff-previous
            band = (stage.cutoff, width) if adaptive else None
            price = frozen if frozen is not None else rate(config, multiplier, band)
            rates[price] += 1
            # There are 10^10 ticks per second, so one tick per
            # original integer is exactly one tenth of a nanosecond.
            saved += (48-price)*width
        tick = stage.ticks-saved
        assert not out or tick > out[-1].ticks
        out.append(Stage(stage.cutoff, stage.log_b, tick))
        previous = stage.cutoff
    assert out[-1].ticks <= direct.path(0)[0]*direct.ideal(out[-1])
    print("rates", sorted(rates.items()), "published", f"{out[-1].ticks/direct.YEAR:.6f}")
    return out


def tiled():
    base = direct.calendar(1, 58, True)
    for config in BOUNDARY:
        print("tiled", config[0]//2**20, "MiB")
        stages = releases(base, config, "tiled", True)
        for ms, previous in enumerate((50456702, 50456796)):
            days = direct.crossing(stages, ms, True)
            print("matched years, percent, speed", (previous-days)/365.25,
                  100*(previous-days)/previous, previous/days)


def costing():
    for config in CONFIGS:
        beta, records, marks = components(config)
        print("generation", config, "base, records, marks, total",
              *(round(x, 8) for x in (beta, records, marks, beta+records+marks)),
              "price", rate(config)/10, "factor vs 4.8", (4.8-beta)/(records+marks))
    base = direct.calendar(1, 58, True)
    assert len(base) == 2219 and direct.TICKS == 10**10
    old = (50_485_552, 50_485_641)
    for frozen in (48, 41, 40):
        stages = releases(base, LARGE, 1, False, frozen)
        days = tuple(direct.crossing(stages, ms, True) for ms in (0, 1))
        assert days == {48: old, 41: (50449695, 50449785), 40: (50444566, 50444657)}[frozen]
    matched = (50456702, 50456796)
    for config, factor in [(c, 1) for c in BOUNDARY]+[(c, "pilot") for c in CONFIGS]:
        print("extra", factor, config[0]//2**20, "MiB", components(config))
        stages = releases(base, config, factor, True)
        days = tuple(direct.crossing(stages, ms, True) for ms in (0, 1))
        print("matched savings", *(round((o-n)/365.25, 4) for o, n in zip(matched, days)))
    for multiplier in (1, 1.5, 2):
        for adaptive in (False, True):
            for config in CONFIGS:
                if not adaptive and multiplier == 1 and config == LARGE:
                    assert rate(config) == 40
                    continue
                print("case", multiplier, adaptive, config[0]//2**20, "MiB")
                stages = releases(base, config, multiplier, adaptive)
                days = tuple(direct.crossing(stages, ms, True) for ms in (0, 1))
                if adaptive and multiplier == 1 and config == OLD:
                    assert days == matched
                print("savings", *(round((o-n)/365.25, 4) for o, n in zip(old, days)))


if __name__ == "__main__":
    physical()
    replay()
    costing()
    tiled()
