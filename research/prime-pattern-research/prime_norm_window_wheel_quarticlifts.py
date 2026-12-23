"""Compare marginal and common-phase quartic sieve forecasts on fresh primes."""

from collections import Counter, defaultdict
from itertools import combinations
from math import exp, gcd, isqrt, lcm, log, log1p, prod
from random import Random
from time import perf_counter, process_time

import numpy as np

import prime_norm_window_wheel_quarticorbit as orbit
from prime_norm_window_wheel_quarticorbit import LOW, ROWS, band, q


END = isqrt(2**37)
WHEELS = (360, 2520, 27720)


def fresh_periods():
    tested = [p for p in q.primes_to(END) if p > orbit.CEILING]
    orders = {p: (p-1)//orbit.orbit_index(p) for p in tested}
    primes = [p for p in tested if orders[p] > 2048]
    print("end, all, omitted, held out", END, len(tested), len(tested)-len(primes), len(primes))
    start = perf_counter()
    output = orbit.census(primes)
    print("TF17 and new band wall", perf_counter()-start)
    seen, cells, events, checks = [], {}, defaultdict(list), Counter()
    for line in output.splitlines():
        key, *record = line.split()
        data = list(map(int, record))
        if key == "cell":
            v, j, b, n, a, m, both = data
            assert n == a and m == both and 0 <= m <= n
            cells[j, v, b] = (n, m)
        elif key == "bins":
            assert sum(data) == 10909730 and [sum(data[:j]) for j in band.ENDS] == band.EXPECTED
        elif key == "orbit":
            p, step, *hits = data
            assert lcm(orders[p], 2) == step
            grouped = defaultdict(list)
            check = len(seen) % 251 == 0
            for hit in hits:
                j, code = divmod(hit, 128)
                v = code-63
                assert j < step and v in q.VS
                grouped[v, j % 2].append(j)
                if check:
                    y = pow(-2, q.START+j, p)
                    assert (y**4+q.high_sign(v, 0)*y**3+v*y*y+1) % p == 0
                    checks["substitutions"] += 1
            if check:
                counts = Counter({key: len(js) for key, js in grouped.items()})
                for v in q.VS:
                    orbit.roots(p, step, v, counts)
                    checks["polynomials"] += 1
            for row, js in grouped.items():
                assert 1 <= len(js) <= 4 and len(set(js)) == len(js)
                events[row].append((step, js))
            seen.append(p)
        else:
            assert key in ("stats", "cost")
            print(key, *data)
    assert seen == primes and len(cells) == 21*len(ROWS)
    print("checks", dict(checks), "TF17, survive held out", band.combine(cells.values()))
    return cells, events, sum(log1p(-1/p) for p in primes)


def wheel_primes():
    periods = {}
    for p in q.primes_to(251):
        if p < 5:
            continue
        step = lcm((p-1)//orbit.orbit_index(p), 2)
        if WHEELS[-1] % step == 0:
            assert step % 77
            periods[p] = step
    for w in WHEELS:
        print("wheel", w, "primes", [p for p, d in periods.items() if w % d == 0])
    return periods


def compressed(v, periods):
    # All offsets are relative to the same even start as the census.
    initial = np.ones(360, dtype=bool)
    base = initial.copy()
    masks = {m: np.full(360, (1 << m)-1, dtype=np.int32) for m in (7, 11)}
    for p, step in periods.items():
        g = gcd(360, step)
        m = step//g
        y = pow(-2, q.START, p)
        for j in range(step):
            if (y**4+q.high_sign(v, 0)*y**3+v*y*y+1) % p == 0:
                if p in LOW:
                    initial[j::step] = False
                if m == 1:
                    base[j::step] = False
                else:
                    masks[m][j % g::g] &= ~(1 << (j % m))
            y = -2*y % p
    return initial, base, masks


def expand(base, masks, w):
    j = np.arange(w, dtype=np.int32)
    live = np.tile(base, w//360)
    for m in masks:
        if w % m == 0:
            live &= ((masks[m][j % 360] >> (j % m)) & 1).astype(bool)
    return live


def direct_wheel(v, periods, w):
    live = np.ones(w, dtype=bool)
    for p, step in periods.items():
        if w % step:
            continue
        for j in range(step):
            x = pow(2, q.START+j, p)
            if (x**4+q.high_sign(v, j % 2)*x**3+v*x*x+1) % p == 0:
                live[j::step] = False
    return live


def forecast(events, live):
    # A hit at j has conditional probability g/D on each compatible phase.
    w, size = len(live), int(live.sum())
    assert size
    counts, factors = {}, {}
    marginal = 0.
    for step, hits in events:
        g = gcd(w, step)
        if g not in counts:
            counts[g] = live.reshape(-1, g).sum(axis=0).tolist()
            factors[g] = np.ones(g)
        total = 0
        if len(hits) == 1:
            r = hits[0] % g
            total = counts[g][r]
            factors[g][r] *= 1-g/step
        else:
            for r, n in Counter(j % g for j in hits).items():
                total += n*counts[g][r]
                factors[g][r] *= 1-g*n/step
        rate = total*g/(step*size)
        marginal += log1p(-rate) if rate < 1 else -float("inf")
    conditional = np.ones(w)
    for g, weights in factors.items():
        conditional.reshape(-1, g)[:] *= weights
    return exp(marginal), float(conditional[live].mean())


def joint_check():
    rng = Random(20261220364)
    counts = Counter()
    for w in (2, 6, 12):
        for steps in combinations((4, 6, 8, 10, 12, 14, 18), 3):
            events = [(d, rng.sample(range(d), rng.randint(1, min(3, d)))) for d in steps]
            live = np.array([rng.randrange(2) for _ in range(w)], dtype=bool)
            live[0] = True
            marginal, mixture = forecast(events, live)
            reduced = [d//gcd(w, d) for d in steps]
            neighbors = [(i, j) for i, j in combinations(range(3), 2)
                         if gcd(reduced[i], reduced[j]) > 1]
            period = lcm(*reduced)
            exact = lower = upper = 0.
            means = [0.]*3
            for x in np.flatnonzero(live).tolist():
                sets = [{k for k in range(period) if (x+w*k) % d in js} for d, js in events]
                rates = [len(hit)/period for hit in sets]
                for i, rate in enumerate(rates):
                    means[i] += rate
                exact += 1-len(set.union(*sets))/period
                lower += sum(rates[i]*rates[j] for i, j in neighbors)
                upper += sum(len(sets[i] & sets[j])/period for i, j in neighbors)
            n = int(live.sum())
            assert abs(marginal-prod(1-x/n for x in means)) < 1e-12
            assert -lower-1e-10 <= exact-mixture*n <= upper+1e-10
            counts["shared" if neighbors else "coprime"] += 1
            if abs(exact/n-mixture) > 1e-10:
                assert neighbors
                counts["nonexact"] += 1
                if counts["nonexact"] == 1:
                    print("counterexample", live.tolist(), events, mixture, exact/n)
    assert counts["coprime"] and counts["nonexact"]
    print("joint checks", dict(counts))


def predictions(events, ordinary):
    periods = wheel_primes()
    timers, predictions = Counter(), {}
    previous = orbit.wheel()
    for v in q.VS:
        start = process_time()
        initial, base, masks = compressed(v, periods)
        timers["compressed"] += process_time()-start
        for name, w in (("low", 360), ("360", 360), ("2520", 2520), ("27720", 27720)):
            start = process_time()
            live = initial if name == "low" else expand(base, masks, w)
            timers["expand "+name] += process_time()-start
            start = process_time()
            if name != "low":
                assert np.array_equal(live, direct_wheel(v, periods, w))
            timers["direct"] += process_time()-start
            for b in (0, 1):
                row = v, b
                mask = live.copy()
                mask[1-b::2] = False
                if name == "low":
                    assert np.array_equal(mask, np.array(previous[v, b, 360]) > 0)
                    predictions[row] = {"ordinary": ordinary,
                                        "orbit": sum(log1p(-2*len(js)/d) for d, js in events[row])}
                start = process_time()
                marginal, mixture = forecast(events[row], mask)
                timers["predict "+name] += process_time()-start
                predictions[row][name+" marginal"] = log(marginal)
                predictions[row][name+" mixture"] = log(mixture)
                if w == WHEELS[-1]:
                    predictions[row]["rotated"] = log(forecast(events[row], np.roll(mask, 2))[1])
    print("seconds", {k: round(t, 5) for k, t in timers.items()})
    return predictions


def score(cells, predictions):
    for start in (0, 10):
        errors = Counter()
        n_total = m_total = 0
        for row in ROWS:
            n, m = band.combine(cells[j, *row] for j in range(start, start+10))
            assert 0 < m <= n
            n_total += n
            m_total += m
            observed = log(m/n)
            for model, prediction in predictions[row].items():
                errors[model] += n*(prediction-observed)**2
        print("group, initial and survivors", start+1, n_total, m_total)
        for name, err in errors.items():
            print(name, round(err, 9), "relative saving vs low",
                  round(1-err/errors["low marginal"], 7))
        print("increment over 2520 mixture and 27720 marginal",
              *(1-errors["27720 mixture"]/errors[k] for k in ("2520 mixture", "27720 marginal")))


if __name__ == "__main__":
    joint_check()
    cells, events, ordinary = fresh_periods()
    score(cells, predictions(events, ordinary))
