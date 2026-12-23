"""Matched P-1 stage-two schedules for the two short cofactor searches."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE.parent / "yields.json").read_bytes())
PRODUCT = DATA["product_seconds"]
SQUARE = DATA["square_seconds"]
CAPS = (24, 48, 96)


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes(len(range(p*p, limit + 1, p)))
    return [p for p in range(2, limit + 1) if sieve[p]]


def lcm_to(bound):
    powers = []
    for p in primes(bound):
        power = p
        while power * p <= bound:
            power *= p
        powers.append(power)
    return prod(powers)


def addition_chain(exponents, cutoff):
    """Split largest pending exponent into two reusable, smaller powers."""
    pending = set(exponents) | {1}
    pending.discard(0)
    chain = []
    while len(pending) > 1:
        n = max(pending)
        pending.remove(n)
        high = max(pending)
        if n % 2 == 0 and (n // 2 in pending or high * cutoff <= n):
            a = n // 2
        elif high * cutoff <= n:
            a = n - 1
        else:
            a = max((v for v in pending if n - v in pending), default=high)
        b = n - a
        pending.update((a, b))
        chain.append((n, a, b))
    return chain[::-1]


def setup(babies, wheel, first):
    """A common exponent translation preserves all covered orders."""
    seeds = [wheel**2 * (2 * first + 1), 2 * wheel**2]
    options = []
    for shift in sorted({0, 1, min(babies)**2}):
        powers = [b*b - shift for b in babies] + [(wheel*first)**2 - shift]
        for cutoff in (1.5, 2, 3, 4):
            chain = addition_chain(powers + seeds, cutoff)
            squares = sum(a == b for _, a, b in chain)
            products = len(chain) - squares
            options.append((squares*SQUARE + products*PRODUCT, squares, products, shift, chain))
    return min(options)


def maximum_matching(edges, offsets):
    """Find disjoint pairs within one signed residue class by augmenting paths."""
    graph = defaultdict(list)
    for offset in offsets:
        for p, q in edges[offset]:
            graph[p].append(q)
    matched = {}

    def augment(p, seen):
        for q in graph[p]:
            if q in seen:
                continue
            seen.add(q)
            if q not in matched or augment(matched[q], seen):
                matched[q] = p
                return True
        return False

    for p in graph:
        augment(p, set())
    return matched


def choices(members, prime_set, wheel, residue, width, limit):
    """At each size keep the offset adding the most pairs to the current graph."""
    offsets = [residue + k*wheel for k in range(-(width//2), (width + 1)//2)]
    edges = {b: [(p, p-2*b) for p in members if p-2*b in prime_set] for b in offsets}
    selected = []
    frontier = []
    for _ in range(min(limit, width)):
        candidates = []
        for b in offsets:
            if b in selected:
                continue
            pairs = maximum_matching(edges, selected + [b])
            candidates.append((len(pairs), -abs(b), b, pairs))
        count, _, best, pairs = max(candidates)
        selected.append(best)
        frontier.append((count, tuple(selected), pairs))
    return frontier


def allocate(frontiers, capacity):
    """Optimize the slot counts per residue class over the greedy frontiers."""
    states = {0: (0, ())}
    for frontier in frontiers:
        updated = {}
        for used, (total, indices) in states.items():
            for i, (count, _, _) in enumerate(frontier):
                slots = used + i + 1
                if slots > capacity:
                    break
                candidate = total + count, indices + (i,)
                if slots not in updated or candidate > updated[slots]:
                    updated[slots] = candidate
        states = updated
    return states


def schedule(prime_list, wheel, signed, matching):
    paired = set()
    jobs = []
    for q, p in matching.items():
        jobs.append(((p + q)//(2*wheel), abs(p - q)//2))
        paired.update((q, p))
    singles = {}
    for b in sorted(signed, key=abs):
        singles.setdefault(b % wheel, b)
        singles.setdefault(-b % wheel, -b)
    for p in prime_list:
        if p not in paired:
            b = singles[p % wheel]
            jobs.append(((p - b)//wheel, abs(b)))
    return sorted(jobs)


def contiguous(prime_list, wheel, cap, scale):
    """Exact conventional interval matching with the earliest available partner."""
    offsets = []
    b = 1
    while len(offsets) < cap:
        if gcd(b, wheel) == 1:
            offsets.append(b)
        b += 1
    available = set(prime_list)
    inverse = pow(scale, -1, wheel)
    matches = {}
    for p in prime_list:
        if p not in available:
            continue
        for n in range((-p * inverse) % wheel, offsets[-1] + 1, wheel):
            q = p + 2*scale*n
            if q in available:
                matches[q] = p
                available.remove(q)
                break
    return schedule(prime_list, wheel, [b*scale for b in offsets], matches)


def scaled_partners(prime_list, wheel, jobs):
    """Use spare factors of kD +/- b to pair a prime with a small multiple of another."""
    babies = sorted({b for _, b in jobs})
    limit = jobs[-1][0]*wheel + max(babies)
    check(limit < prime_list[0]**2, "an endpoint could contain two target primes")
    multiples = {m*r: r for r in prime_list for m in range(1, limit//r + 1) if gcd(m, wheel) == 1}
    singles, partner = {}, {}
    graph = defaultdict(dict)
    primes_set = set(prime_list)
    for k, b in jobs:
        p, q = k*wheel - b, k*wheel + b
        if p in primes_set and q in primes_set and p not in partner and q not in partner:
            partner[p], partner[q] = q, p
            graph[p][q] = graph[q][p] = (k, b)
        for r in (p, q):
            if r in primes_set:
                singles[r] = (k, b)
    # The schedule may include a singleton coinciding with one endpoint of a
    # different pair. Reconstructing its initial matching greedily can lose
    # edges, so the original schedule always competes with the revised one.
    for k in range(jobs[0][0], jobs[-1][0] + 1):
        for b in babies:
            p = multiples.get(abs(k*wheel - b))
            q = multiples.get(k*wheel + b)
            if p and q and p != q:
                graph[p][q] = graph[q][p] = (k, b)
    for p in prime_list:
        if p in partner:
            continue
        for q in graph[p]:
            if q not in partner:
                partner[p], partner[q] = q, p
                break
        if p in partner:
            continue
        for q in graph[p]:
            t = partner[q]
            u = next((r for r in graph[t] if r != p and r not in partner), None)
            if u:
                partner[t], partner[u] = u, t
                partner[p], partner[q] = q, p
                break
    revised = {singles[p] for p in prime_list if p not in partner}
    revised.update(graph[p][q] for p, q in partner.items() if p < q)
    if len(revised) < len(jobs):
        return sorted(revised)
    return jobs


def summarize(prime_list, wheel, jobs, method, parameter):
    first, last = jobs[0][0], jobs[-1][0]
    babies = sorted({b for k, b in jobs})
    check(first > 0 and last > first and len(babies) <= 96, "invalid setup range")
    cost, squares, products, shift, chain = setup(babies, wheel, first)
    # Copy the first difference into the accumulator. The final center advance
    # uses the current ratio, so its successor is unnecessary.
    advances = 2*(last - first) - 1
    multiplications = len(jobs) - 1 + advances
    return dict(method=method, parameter=parameter, wheel=wheel, slots=len(babies),
                primes=len(prime_list), pairs=len(prime_list) - len(jobs),
                differences=len(jobs), first=first, last=last, advances=advances,
                setup_squares=squares, setup_products=products, translation=shift,
                total_operations=multiplications + len(chain),
                seconds=multiplications*PRODUCT + cost)


def candidates(prime_list, bound):
    prime_set = set(prime_list)
    for wheel in (30, 60, 90, 120, 140, 150, 180, 210, 330, 390, 420):
        residues = [r for r in range(1, wheel//2) if gcd(r, wheel) == 1]
        for cap in CAPS:
            if cap < len(residues):
                continue
            scale = next(i for i in (7, 11, 13, 17) if wheel % i)
            for g in (1, scale):
                if g*wheel//2 >= bound:
                    continue
                jobs = contiguous(prime_list, wheel, cap, g)
                yield summarize(prime_list, wheel, jobs, "uniform", g), jobs
                if g == 1 and wheel in (30, 60, 140, 210, 420):
                    revised = scaled_partners(prime_list, wheel, jobs)
                    yield summarize(prime_list, wheel, revised, "multiples", g), revised
        if wheel not in (210, 420):
            continue
        lanes = defaultdict(list)
        for p in prime_list:
            lanes[p % wheel].append(p)
        widths = [4, 8, 16]
        if wheel == 210 and bound == 15000:
            widths.append(32)
        for width in widths:
            fronts = [choices(lanes[r], prime_set, wheel, r, width, 6) for r in residues]
            allocations = allocate(fronts, max(CAPS))
            for cap in CAPS:
                if cap not in allocations:
                    continue
                count, indices = allocations[cap]
                signed, pairs = [], {}
                for i, frontier in zip(indices, fronts):
                    _, offsets, matched = frontier[i]
                    signed.extend(offsets)
                    pairs.update(matched)
                check(count == len(pairs), "overlapping lanes")
                jobs = schedule(prime_list, wheel, signed, pairs)
                yield summarize(prime_list, wheel, jobs, "independent", width), jobs
                if bound == 15000:
                    revised = scaled_partners(prime_list, wheel, jobs)
                    yield summarize(prime_list, wheel, revised, "independent+multiple", width), revised


def audit(prime_list, row, jobs):
    """Independently recover coverage from the selected centers and baby powers."""
    wheel = row["wheel"]
    check(len(jobs) == len(set(jobs)), "duplicate product")
    limit = jobs[-1][0]*wheel + max(b for _, b in jobs)
    check(limit < prime_list[0]**2, "endpoint too large")
    factors = {v: r for r in prime_list for v in range(r, limit+1, r)}
    uncovered = set(prime_list)
    explicit = set()
    scaled = {}
    for k, b in jobs:
        a = k * wheel
        for endpoint in (abs(a - b), a + b):
            explicit.add(endpoint)
            r = factors.get(endpoint)
            if r and r != endpoint:
                scaled[r] = dict(order=r, multiplier=endpoint//r, k=k, b=b)
            if r in uncovered:
                check((a*a - b*b) % r == 0, "power identity")
                uncovered.remove(r)
    check(not uncovered, "uncovered prime")
    missing = set(prime_list) - explicit
    row["requires_scaled_order"] = len(missing)
    row["scaled_multipliers"] = dict(Counter(scaled[p]["multiplier"] for p in missing))
    row["examples"] = [scaled[p] for p in sorted(missing)[:3]]
    row["babies"] = sorted({b for _, b in jobs})
    row["schedule_sha256"] = sha256(json.dumps(jobs).encode()).hexdigest()
    _, _, _, h, chain = setup(row["babies"], wheel, row["first"])
    uses = Counter(n for _, a, b in chain for n in (a, b))
    k = row["first"]
    uses.update([b*b-h for b in row["babies"]] + [(k*wheel)**2-h, wheel**2*(2*k+1), 2*wheel**2])
    live = {1}
    peak = 1
    for n, a, b in chain:
        check(a in live and b in live, "missing setup register")
        live.add(n)
        peak = max(peak, len(live))
        for exponent in (a, b):
            uses[exponent] -= 1
            if not uses[exponent]:
                live.remove(exponent)
    row["peak_setup_residues"] = peak


def trace_control(row, jobs, x, q):
    """Count an alternative Lucas trace schedule, excluding the initial inversion."""
    inverse = pow(x, -1, q)
    traces = {0: 2, 1: (x + inverse) % q}
    squares = products = 0

    def make(n):
        nonlocal squares, products
        if n not in traces:
            j = n // 2
            if n % 2:
                traces[n] = (make(j)*make(j+1) - traces[1]) % q
                products += 1
            else:
                traces[n] = (make(j)**2 - 2) % q
                squares += 1
        return traces[n]

    wheel, first = row["wheel"], row["first"]
    for b in row["babies"]:
        make(b)
    step = make(wheel)
    previous, giant = make(first*wheel), make((first+1)*wheel)
    for n, value in traces.items():
        check(value == (pow(x, n, q) + pow(inverse, n, q)) % q, "trace setup")
    k = first + 1
    accumulator = None
    for center, baby in jobs:
        while k < center:
            previous, giant = giant, (step*giant - previous) % q
            k += 1
        difference = ((previous if center == first else giant) - traces[baby]) % q
        accumulator = difference if accumulator is None else accumulator*difference % q
    advances = row["last"] - first - 1
    seconds = squares*SQUARE + (products + advances + len(jobs) - 1)*PRODUCT
    row["trace"] = dict(setup_squares=squares, setup_products=products, advances=advances,
                        seconds_before_inverse=seconds, inverse_budget_seconds=row["seconds"] - seconds)
    return accumulator


def replay(row, jobs, x, q):
    """Execute the exact power chain, finite differences and product modulo q."""
    wheel, first = row["wheel"], row["first"]
    _, _, _, shift, chain = setup(row["babies"], wheel, first)
    values = {0: 1, 1: x}
    for n, a, b in chain:
        values[n] = values[a]*values[b] % q
    for n, value in values.items():
        check(value == pow(x, n, q), "chain power")
    giant = values[(first*wheel)**2 - shift]
    ratio = values[wheel**2 * (2*first + 1)]
    delta = values[2*wheel**2]
    accumulator = None
    k, operations = first, len(chain)
    for center, baby in jobs:
        while k < center:
            giant = giant*ratio % q
            operations += 1
            k += 1
            if k < row["last"]:
                ratio = ratio*delta % q
                operations += 1
        difference = (giant - values[baby*baby - shift]) % q
        if accumulator is None:
            accumulator = difference
        else:
            accumulator = accumulator*difference % q
            operations += 1
    check(operations == row["total_operations"], "operation count")
    return accumulator


def compare(b1, b2):
    prime_list = [p for p in primes(b2) if p > b1]
    small = primes(isqrt(b2))
    trial = [p for p in range(b1+1, b2+1, 2) if all(p % d for d in small)]
    check(trial == prime_list, "prime lists")
    source = next(row for row in DATA["rows"] if row["b1"] == b1 and row["b2"] == b2)
    exponent = lcm_to(b1)
    stage_one = [(2*p*exponent).bit_length() - 1 for p in DATA["targets"]]
    check(len(stage_one) == 11, "target list")
    controls = []
    for record in DATA["witnesses"]:
        p, q = record["p"], int(record["q"])
        check(pow(2, p, q) == 1, "control factor")
        x = pow(3, 2*p*exponent, q)
        order = (q-1)//gcd(q-1, 2*p*exponent)
        controls.append((p, q, x, 1 if x == 1 else order))
    rows = []
    winners = {}
    for row, jobs in candidates(prime_list, b1):
        rows.append(row.copy())
        if row["method"] == "uniform" and row["parameter"] == 1 and row["wheel"] == 210 and row["slots"] == 24:
            check(row["differences"] + row["advances"] + 1 == source["products"], "reference")
            winners["reference"] = row, jobs
        for cap in CAPS:
            name = str(cap)
            if row["slots"] <= cap and (name not in winners or row["seconds"] < winners[name][0]["seconds"]):
                winners[name] = row, jobs
    reference = winners["reference"][0]
    for name, (row, jobs) in winners.items():
        audit(prime_list, row, jobs)
        row["replayed_hits"] = []
        for p, q, x, order in controls:
            result = replay(row, jobs, x, q)
            trace = trace_control(row, jobs, x, q)
            if order == 1 or order in prime_list:
                check(result == 0 and trace == 0, "historical factor missed")
            if result == 0:
                row["replayed_hits"].append(p)
        row["reduction_with_setup"] = 1 - row["seconds"]/reference["seconds"]
        row["reduction_vs_old_no_setup"] = 1 - row["seconds"]/(PRODUCT*source["products"])
        ready = done = 0
        for length in stage_one:
            ready += length*SQUARE + row["seconds"]
            done = max(ready, done) + DATA["gcd_seconds"]
        row["serial_seconds"] = ready + len(stage_one)*DATA["gcd_seconds"]
        row["overlap_seconds"] = done
    return dict(b1=b1, b2=b2, source_products_no_setup=source["products"],
                stage_one_squares=stage_one, controls=[dict(p=p, order_bound=r) for p, _, _, r in controls],
                plans={key: row for key, (row, _) in winners.items()}, trials=rows)


if __name__ == "__main__":
    result = dict(targets=DATA["targets"], product_seconds=PRODUCT, square_seconds=SQUARE,
                  gcd_seconds=DATA["gcd_seconds"], ranges=[])
    for bounds in ((7500, 60000), (15000, 180000)):
        trial = compare(*bounds)
        result["ranges"].append(trial)
        for name, row in trial["plans"].items():
            print(*bounds, name, row["method"], row["wheel"], row["parameter"],
                  row["pairs"], row["total_operations"], round(row["seconds"], 3))
    text = json.dumps(result, indent=2) + "\n"
    if sys.argv[1:] == ["--record"]:
        (HERE / "plans.json").write_text(text)
    elif sys.argv[1:]:
        sys.exit("usage: python3 -B plan.py [--record]")
    else:
        check((HERE / "plans.json").read_text() == text, "saved plan differs")
