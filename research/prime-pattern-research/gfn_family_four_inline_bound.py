"""Independent analytic warp-load model for the fixed fourth-power geometry."""

from math import expm1, fsum, log1p


SIDE = 2675
BUCKETS = 1024
SPAN = 1 << 22
EDGE = 12 / SPAN
END = 4095


def occupancy():
    mass = (1 - 1 / BUCKETS) ** SIDE
    for d in range(SIDE + 1):
        yield d, mass
        mass *= (SIDE - d) / ((d + 1) * (BUCKETS - 1))
        if not mass:
            break


def fraction(width, n):
    """First and second moments of the fraction of occupied bit positions."""
    miss = (1 - 1 / width) ** n
    both = 1 - 2 * miss + (1 - 2 / width) ** n
    return 1 - miss, (1 - miss) / width + (1 - 1 / width) * both


def mask(n, corrected):
    coarse, coarse2 = fraction(8, n)
    fine, fine2 = fraction(16, n)
    normal = 1 - 12 / 4096
    bypass = 12 / (65536 if corrected else 4096)
    high_only = 1 - normal - bypass
    mean = coarse**2 * (normal * fine + high_only)
    second = coarse2**2 * (normal**2 * fine2 + 2 * normal * high_only * fine
                          + high_only**2)
    return mean + bypass, second + 2 * bypass * mean + bypass**2


def oracle(n, previous):
    """Probability of at least one exact rounded hit, by r modulo 4 and bucket."""
    def hit(count):
        return 1 - (1 - 4 * count / SPAN) ** n

    edge = 0.0
    for r in range(12):
        current = 1 + r // 4
        total = 3 + int(r % 4 == 0)
        edge += hit(total - current if previous else current) / SPAN
    if previous:
        return edge
    return edge + (1 - EDGE) * (hit(4) + 3 * hit(3)) / 4


def issue(probability, lanes):
    return 1 if probability >= 1 else -expm1(lanes * log1p(-probability))


def cost(heads, corrected, lanes, mode="mask"):
    # Each instruction has a probability of being issued by a single lane.
    # Keep the within-bucket second moment to bound the shared-table error.
    issued = error = comparisons = lane_links = warp_links = 0.0
    for previous in (False, True):
        active = EDGE if previous else 1.0
        events = {}

        def record(name, first, second):
            weight = events.setdefault(name, [0.0, 0.0])
            weight[0] += mass * first
            weight[1] += mass * second

        for d, mass in occupancy():
            n = max(d - heads, 0)
            if mode == "oracle":
                mean = oracle(n, previous)
                second = active * mean  # Conservative bound on the second moment.
            elif previous or mode == "unfiltered":
                mean, second = active, active**2
            else:
                mean, second = mask(n, corrected)
            if heads == 0:
                record("bitmap", active, active**2)
                record("head", mean, second)
            else:
                record("head", active, active**2)
                if heads == 2 and d:
                    record("second", active, active**2)
                if heads == 1 or (d >= 2 and mode != "unfiltered"):
                    record("bitmap", active, active**2)
            reads = n
            if heads and d >= heads and mode != "free_stop":
                reads += 1
            for j in range(reads):
                record(j, mean, second)
            comparisons += mass * (active * min(d, heads) + mean * n)
            lane_links += mass * mean * reads
        for event, (first, second) in events.items():
            if first == 0 or first == active:
                second = first**2
            price = issue(first, lanes)
            variance = max(0, second - first**2) / BUCKETS
            curvature = lanes * (lanes - 1) / 2
            if first > .01:
                curvature = (price - lanes * first * (1 - first)**(lanes - 1)) / first**2
            error += min(price, curvature * variance)
            issued += price
            if isinstance(event, int):
                warp_links += price
    return issued, error, comparisons, lane_links, warp_links


def price(heads, corrected, mode):
    full = cost(heads, corrected, 32, mode)
    short = cost(heads, corrected, SIDE % 32, mode)
    mixed = [(83 * a + b) / 84 for a, b in zip(full, short, strict=True)]
    print("heads, corrected, mode, full reads, full links, mixed reads, error,"
          " lane compares, lane links, mixed links", heads, corrected, mode,
          *(round(x, 9) for x in (full[0], full[4], *mixed)))
    return mixed


def marked_rows(limit, order):
    """Chance the oldest row is marked, conditioned on bucket size d."""
    all_marked = none_marked = 1.0
    for d, mass in occupancy():
        marked = {"early": 1 - none_marked, "late": all_marked,
                  "random": limit / SIDE}[order] if d else 0.0
        yield d, mass, marked
        if d < SIDE:
            all_marked *= max(0, limit - d) / (SIDE - d)
            none_marked *= max(0, SIDE - limit - d) / (SIDE - d)


def partial_stop(limit, order):
    rows = list(marked_rows(limit, order))
    overhead = limit - BUCKETS * fsum(mass * marked for _, mass, marked in rows)
    total = 0.0
    for previous in (False, True):
        active = EDGE if previous else 1.0
        for lanes, warps in ((32, 83), (19, 1)):
            price = 2 * issue(active, lanes)
            tail = 0.0
            for d, mass, marked in rows[:0:-1]:
                admit = active if previous else mask(d - 1, True)[0]
                price += issue(tail + (1 - marked) * mass * admit, lanes)
                tail += mass * admit
            total += warps * price / 84
    print("limit, order, extra atomics, reads", limit, order, round(overhead, 5),
          round(total, 7))


def terminal_checks():
    mask32 = (1 << 32) - 1
    for value in (0, 4095, 65535, SPAN - 1, mask32):
        for i in range(SIDE):
            word = ((value >> 3) << 13 | (i & 1) << 12 | (SIDE + i // 2)) & mask32
            assert SIDE <= word & END <= 4012
            assert 2 * ((word & END) - SIDE) + ((word >> 12) & 1) == i
            coarse = (value & -SPAN) | ((word >> 13) << 3)
            assert coarse == value & -8 and coarse >> 12 == value >> 12
    for base in (0, 4096, 65536, SPAN, 1 << 32):
        for raw in range(base - 16, base + 16):
            for delta in range(13):
                r = ((raw & -4) + delta) & mask32
                assert (r - (raw & -8)) & mask32 <= 16


def main():
    assert abs(fsum(mass for _, mass in occupancy()) - 1) < 1e-12
    assert abs(oracle(1, False) + oracle(1, True) - 13 / SPAN) < 1e-14
    for corrected in (False, True):
        base = price(0, corrected, "mask")
        test = price(1, corrected, "mask")
        print("saved, bracket, comparisons ratio",
              1 - test[0] / base[0], 1 - test[0] / (base[0] - base[1]),
              1 - (test[0] - test[1]) / base[0], test[2] / base[2])
        price(1, corrected, "free_stop")
        price(2, corrected, "mask")
    price(1, True, "oracle")
    price(2, True, "unfiltered")
    terminal_checks()
    for limit in (320, 640, 960, 1420):
        for order in ("early", "random", "late"):
            partial_stop(limit, order)
    partial_stop(SIDE, "random")


if __name__ == "__main__":
    main()
