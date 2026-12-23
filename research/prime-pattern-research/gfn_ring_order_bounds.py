"""Exact control envelopes and local time curvature for the two cooperative pilots."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations

from gfn_ring_address_replay import MANIFEST, Trial, transforms
from gfn_ring_rows_replay import TARGET, verified_rows


ROW_ID = "288ff464154f44e796167de04ab9e77c"
ADDRESS_ID = "1e0ccc8cd9aa4024aad94e1997cac6d7"
LIMIT = 1-Fraction(TARGET)/100


def predict(order, control, duplicate):
    """Interpolate the control time at R and return the weight on curvature."""
    c, r, d = (order.index(label) for label in "CRD")
    slope = (duplicate-control)/(d-c)
    trend = control+(r-c)*slope
    weight = Fraction((r-c)*(r-d), 2)
    return trend, weight


def verify_prediction():
    for labels in permutations("CRD"):
        for bend in range(-10, 11):
            series = [Fraction(100+7*i+bend*i*(i-1)//2) for i in range(3)]
            values = dict(zip(labels, series, strict=True))
            trend, weight = predict(labels, values["C"], values["D"])
            assert values["R"] == trend+weight*bend
            assert weight == (Fraction(-1, 2) if labels[1] == "R" else 1)


@dataclass(frozen=True)
class Bound:
    revised: Fraction
    maximum: Fraction
    trend: Fraction
    leverage: Fraction

    @property
    def required(self):
        return self.revised/LIMIT

    def min_bend(self):
        return max(0, (self.required-self.trend)/self.leverage)


def summarize(rows):
    revised = maximum = trend = leverage = Fraction(0)
    for row in rows:
        control, alternative, duplicate = (Fraction(row.times[a]) for a in "CRD")
        estimate, weight = predict(row.order, control, duplicate)
        assert estimate > 0
        revised += alternative
        maximum += max(control, duplicate)
        trend += estimate
        leverage += abs(weight)*row.steps
    return Bound(revised, maximum, trend, leverage)


def evaluate(rows):
    assert len(rows) == 72 and sum(r.steps for r in rows) == 2340
    groups = {"all": rows, "bracketed": [r for r in rows if r.order[1]=="R"]}
    for phase in "MP":
        groups[phase] = [r for r in rows if r.phase == phase]
    assert [len(g) for g in groups.values()] == [72, 24, 36, 36]
    summaries = {key: summarize(group) for key, group in groups.items()}
    print("Group, maximum saving %, affine saving %, excess over maximum ms, bend µs/step")
    for key, result in summaries.items():
        numbers = [100*(1-result.revised/reference) for reference in (result.maximum, result.trend)]
        numbers.extend([result.required-result.maximum, result.min_bend()*1000])
        print(key, *(f"{float(value):.9f}" for value in numbers))
    key = max(summaries, key=lambda k: summaries[k].min_bend())
    cap = summaries[key].min_bend()
    # One choice of signs simultaneously maximizes every group's counterfactual.
    for group in groups.values():
        baseline = 0
        for row in group:
            control, duplicate = (Fraction(row.times[a]) for a in "CD")
            value, weight = predict(row.order, control, duplicate)
            bend = cap*row.steps*(1 if weight > 0 else -1)
            hypothetical = dict(C=control, D=duplicate, R=value+weight*bend)
            first, second, third = (hypothetical[a] for a in row.order)
            assert first-2*second+third == bend
            baseline += hypothetical["R"]
        assert baseline >= summarize(group).required
    tight = summaries[key]
    assert not cap or tight.trend+cap*tight.leverage == tight.required
    print("Within-control saving possible", all(t.maximum >= t.required for t in summaries.values()))
    print("Simultaneous minimum bend µs/step", float(cap*1000), "binding group", key)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    verify_prediction()
    for name, args in (("rows", (ROW_ID,)), ("addresses", (ADDRESS_ID, Trial, MANIFEST, transforms))):
        with redirect_stdout(None):
            samples = verified_rows(*args)
        print(name)
        evaluate(samples)
