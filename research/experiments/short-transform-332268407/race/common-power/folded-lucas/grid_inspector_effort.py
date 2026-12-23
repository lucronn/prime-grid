"""Reconstruct the December 20 PrimeNet changes and price the direct schedule."""

import json
import resource
from hashlib import sha256
from math import exp, expm1, fsum, log, log1p
from pathlib import Path

import numpy as np
from flint import fmpz

from grid_census import (
    CURRENT,
    DATA,
    FILES,
    GAMMA,
    LIMIT,
    MINIMUM,
    PLAN,
    STEPS,
    YEAR,
    checked_ms,
    parse,
    pm1_model,
    read,
)

RECEIPTS = json.loads(Path(__file__).with_suffix(".json").read_bytes())


def refreshed(name):
    record = RECEIPTS[name]
    raw = read(name)
    if "minus" in record:
        header, *original = raw.decode().splitlines()
        rows = set(original)
        minus, plus = set(record["minus"]), set(record["plus"])
        assert len(rows) == len(original) and minus <= rows and not plus & rows
        ordered = sorted((rows - minus) | plus)
        raw = ("\r\n".join([header, *ordered]) + "\r\n").encode()
        assert not record["tail"] and ordered[-1].split(",")[0] == record["last"]
    assert len(raw) == record["bytes"]
    assert sha256(raw).hexdigest() == record["sha256"]
    return raw


def candidates():
    pages = sorted(key for key in FILES if key.startswith("rows"))
    high_reports = {"tf77.csv", "tail78.csv", "short.csv", "deep.csv", "pm1.csv"}
    assert set(RECEIPTS) == {
        *pages,
        *high_reports,
        *(f"tf{x}.csv" for x in range(96, 100)),
    }
    for depth in range(96, 100):
        assert not refreshed(f"tf{depth}.csv")
    pm = parse(refreshed("pm1.csv").decode(), 999_999_999, 1, 95)
    deep = parse(refreshed("deep.csv").decode(), 999_999_999, 83, 95)
    short = parse(refreshed("short.csv").decode(), 334_199_999, 1, 95)
    high = parse(refreshed("tf77.csv").decode(), LIMIT - 1, 77, 95)
    tail = parse(refreshed("tail78.csv").decode(), 479_999_999, 78, 95)
    assert min(tail) >= LIMIT
    assert all(v[1] for v in pm.values())
    assert {p: v for p, v in short.items() if v[0] >= 77} == {
        p: v for p, v in high.items() if p < 334_200_000
    }
    assert {p: v for p, v in pm.items() if v[0] >= 83} == {
        p: v for p, v in deep.items() if v[1]
    }
    assert {p: v for p, v in high.items() if v[0] >= 83} == {
        p: v for p, v in deep.items() if p < LIMIT
    }
    assert {p: v for p, v in tail.items() if v[0] >= 83} == {
        p: v for p, v in deep.items() if LIMIT <= p < 480_000_000
    }
    assert {p: v for p, v in tail.items() if v[1]} == {
        p: v for p, v in pm.items() if LIMIT <= p < 480_000_000 and v[0] >= 78
    }
    combined = (
        high | short | tail | {p: v for p, v in (pm | deep).items() if p >= LIMIT}
    )
    selected = [np.array(list(combined), dtype=np.int64)]
    depths = [np.array([v[0] for v in combined.values()], dtype=np.int16)]
    supported = {p: v for p, v in combined.items() if v[1]}
    anchor = None
    for j, name in enumerate(pages):
        raw = refreshed(name).partition(b"\r\n\r\n")[0]
        rows = raw.splitlines()[1:]
        if j == 1:
            assert rows[0] == anchor
            rows.pop(0)
        if j == 0:
            anchor = rows[-1]
            assert len(rows) == 100000 and anchor.startswith(b"339586771,")
        # Nine decimal exponent digits, two depth digits. Any extra effort
        # is parsed separately and cross-checked with the global report.
        common = [row for row in rows if row[12:] != b",,,20,,"]
        if common:
            for line in common:
                p, bits, b1, b2, _, ll, prp = line.decode().split(",")
                assert not ll and not prp
                if b1:
                    supported[int(p)] = int(bits), int(b1), int(b2 or b1)
        numbers = np.fromiter((int(row[:9]) for row in rows), np.int64, len(rows))
        levels = np.fromiter((int(row[10:12]) for row in rows), np.int16, len(rows))
        assert (np.diff(numbers) > 0).all() and 10 <= levels.min() <= levels.max() <= 76
        assert numbers[0] >= 334_200_000 and numbers[-1] < LIMIT
        selected.append(numbers)
        depths.append(levels)
    assert pm == supported
    for change in RECEIPTS.values():
        for row in change.get("plus", []):
            assert fmpz(int(row[:9])).is_prime()
    labels = np.concatenate(selected)
    levels = np.concatenate(depths)
    order = np.argsort(labels)
    labels, levels = labels[order], levels[order]
    assert (np.diff(labels) > 0).all() and labels[0] >= MINIMUM
    assert not np.isin(
        labels, [334424399, 332237557, 332417549, 333069361, 335023397, 661257787]
    ).any()
    print("Pool and measured plan", len(labels), int((labels <= PLAN).sum()))
    print("Digest", sha256(labels.astype("<u4").tobytes()).hexdigest())
    return labels, levels, pm


def price(labels, levels, pm):
    timing = checked_ms()
    assert (
        timing["source_sha256"]
        == "97033a36bb1af74953091edc70ce885fb75c6146219d9d478c79938650c742c7"
    )
    step = timing["checked_ms"] / 1000
    source = DATA / "pm1prob.c"
    assert (
        sha256(source.read_bytes()).hexdigest()
        == json.loads((DATA / "effort-ranking.json").read_bytes())["pm1_source_sha256"]
    )
    survive = pm1_model(source)
    denom = labels.astype(np.float64)
    for p, entry in pm.items():
        i = int(labels.searchsorted(p))
        assert labels[i] == p and entry[0] == levels[i]
        denom[i] *= survive(p, *entry)
    cost = labels.copy()
    checkpoint = cost.searchsorted(CURRENT)
    assert cost[checkpoint] == CURRENT
    cost[checkpoint] -= STEPS
    for label, rate in (
        ("GIMPS", (levels - 1) / (GAMMA * denom)),
        ("Mertens", exp(GAMMA) * levels.astype(float) / denom),
    ):
        hazard = -np.log1p(-rate)
        score = hazard / cost
        order = np.argsort(-score)
        cumulative = np.cumsum(hazard[order])
        i = int(cumulative.searchsorted(log(2)))
        last = order[i]
        before = fsum(hazard[order[:i]])
        frac = (log(2) - before) / hazard[last]
        assert 0 < frac <= 1
        assert np.count_nonzero(score > score[last]) == i
        for exponent, bits in [(450_000_000, 77), (480_000_000, 82)]:
            cap = (bits - 1) / GAMMA if label == "GIMPS" else exp(GAMMA) * bits
            assert -log1p(-cap / exponent) / exponent < score[last]
        steps = int(cost[order[: i + 1]].sum())
        lower = (steps - (1 - frac) * cost[last]) * step / YEAR
        limit = np.searchsorted(labels, PLAN, side="right")
        print(
            label,
            "50% tests, final exponent, steps, fractional last, years",
            i + 1,
            int(labels[last]),
            steps,
            float(frac),
            float(lower),
            steps * step / YEAR,
        )
        print(
            "Whole pool and measured plan probabilities",
            -expm1(-cumulative[-1]),
            -expm1(-hazard[:limit].sum()),
        )
        if label == "GIMPS":
            print(
                "Seconds per test, max selected p",
                YEAR / (i + 1),
                int(labels[order[: i + 1]].max()),
            )
            print(
                "Measured number of steps, seconds, per step",
                timing["steps"],
                step * timing["steps"],
                step,
            )
            assert cost[order[:14]].sum() * step <= YEAR < cost[order[:15]].sum() * step
            print(
                "First 14, days, probability",
                labels[order[:14]].tolist(),
                float(cost[order[:14]].sum() * step / 86400),
                -expm1(-cumulative[13]),
            )
            print("Years using 365.25 days", steps * step / (365.25 * 86400))
            prior = np.cumsum(cost[order])
            k = int(prior.searchsorted(110_000 * YEAR / step, side="right"))
            print("At 110000 times benchmark speed", k, -expm1(-cumulative[k - 1]))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    price(*candidates())
