"""Controller replay and independent tariff checks for paired GFN verification scans."""

from collections import Counter
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd


@dataclass(frozen=True)
class Seen:
    seed: int
    end: int
    local: bool
    individual: bool

    @property
    def passed(self):
        return self.end != 0 and self.local and self.individual


def paired(seed, original, merged, fresh):
    """Resolve both originals in order. Each fresh call consumes a paid ticket."""
    def repair(index, start):
        for _ in range(8):
            record = fresh(index, start)
            if record.seed != start:
                raise ValueError("invalid retry identity")
            if record.passed:
                return record.end
        return None

    left = original(0, seed)
    if left.seed != seed:
        raise ValueError("invalid first identity")
    staged = left.local and left.end != 0
    right = None
    if staged:
        right = original(1, left.end)
        if right.seed != left.end:
            raise ValueError("invalid provisional identity")
        if right.local and right.end and merged(left, right):
            return right.end
    middle = left.end if left.passed else repair(0, seed)
    if middle is None:
        return None
    if not staged:
        right = original(1, middle)
        if right.seed != middle:
            raise ValueError("invalid fallback identity")
    if right.passed and right.seed == middle:
        return right.end
    return repair(1, middle)


def verify():
    """Distinct damage domains for the two k=0 rows, k=1 records, and final scans."""
    counts = Counter()
    # Each span has one internal point. Each original can damage any one
    # transition or decision. Independently exercise the first ticket in A.
    defects = ("clean", "zero", "first", "last", "local", "weighted", "diagnostic")
    for m in (5, 8, 10, 14, 25):
        for seed in range(1, m):
            if pow(seed, 32, m) == 0:
                continue
            for a, b, extra, repair in product((*defects, "coherent"), defects, (0, 1), defects):
                damage = int(a != "clean")+int(a == "coherent")+int(b != "clean")+extra
                if damage > 2:
                    continue
                trace = []
                raw = []
                used = [0, 0]
                incident_repairs = 0

                def attempt(start, fault):
                    x = pow(start, 4, m)
                    if fault in ("first", "coherent"):
                        x = (x+1) % m
                    elif fault == "zero":
                        x = 0
                    out = pow(x, 8, m)
                    if fault == "last":
                        out = (out+1) % m
                    elif fault == "coherent":
                        # Deliberately spend two transition faults to pass the first check.
                        out = start**4*x**7 % m
                    k0 = (out == start**4*x**7 % m) ^ (fault == "local")
                    tag = (x+int(fault == "weighted")) % m
                    k1 = (out == start**8*tag**6 % m) ^ (fault == "diagnostic")
                    return Seen(start, out, k0, k1), tag

                def original(i, start):
                    record, tag = attempt(start, (a,b)[i])
                    raw.append(tag)
                    trace.append(("initial", i, start))
                    return record

                def merged(left, right):
                    expected = seed**8*(raw[0]*raw[1])**6*left.end**7 % m
                    return (expected == right.end) ^ bool(extra)

                def fresh(i, start):
                    nonlocal incident_repairs
                    fault = repair if i == 0 and used[i] == 0 else "clean"
                    incident_repairs += int(fault != "clean")
                    used[i] += 1
                    trace.append(("retry", i, start))
                    return attempt(start, fault)[0]

                out = paired(seed, original, merged, fresh)
                assert out is not None
                if gcd(out, m) == 1:
                    assert out == pow(seed, 1024, m)
                if gcd(seed, m) == 1 and m == 5:
                    assert out == pow(seed, 1024, m)
                assert sum(used) <= int(damage > 0)+int(damage >= 2)+2*incident_repairs
                if used[0] and used[1]:
                    counts["both repaired"] += 1
                if len(trace) >= 3 and trace[1][0] == "initial" and used[0]:
                    if trace[1][2] != pow(seed, 32, m):
                        counts["wrong provisional seed"] += 1
                    elif not used[1]:
                        counts["retained suffix"] += 1
                counts["histories"] += 1

    def reject(i, start):
        return Seen(start, 0, False, False)

    def fresh_reject(i, start):
        counts["failed tickets"] += 1
        return reject(i, start)

    assert paired(1, reject, None, fresh_reject) is None and counts["failed tickets"] == 8
    # The failed A diagnostic requires replacement of a provisionally valid B.
    def wrong_middle(i, start):
        return Seen(1, 2, True, False) if not i else Seen(2, 4, True, True)

    history = []
    def fix(i, start):
        history.append((i, start))
        return Seen(start, 1, True, True)

    assert paired(1, wrong_middle, lambda *_: False, fix) == 1
    assert history == [(0, 1), (1, 1)]
    assert counts["retained suffix"] and counts["wrong provisional seed"]
    print("Controller", dict(counts))


# Published primary work sums in milliseconds at the original rates, before
# applying the fixed per-job discount. Check independent marginal bills.
BILLS = (
    (1591069, 3169437, 1591150, 3215992,
     "2882522872783274.701399914993", "2882669706879836.945541745134",
     "57.60534762", "56.93260425"),
    (1607141, 3201376, 1607223, 3248356,
     "2911663237278994.548311013585", "2911811904372940.077303643935",
     "58.41371432", "57.73405751"),
    (1675575, 3337370, 1675656, 3386146,
     "3035769534300798.478076631651", "3035916407905507.250381657292",
     "62.16978633", "61.47585956"),
)


def independent():
    # Current reference uses the higher (integration) branch in all cases.
    year = 31557600
    square, product_time = D(".006885231"), D(".011020750")
    saved = (2295-65)*square-3*product_time
    reserve = 1+16*product_time
    discount = (D("5.451383687508")-D("5.386190571241010"))*312013152
    discount += (D("5.423939039535")-D("5.350468649519841"))*1048234
    per_span = D(".1602131")+D(".005")*1367
    initial = D("51860.75775871159813891905")+318*per_span+D("1.160119797")+D(".002")*13959
    repeat = D("4708.2392289995")+D("1.05")*(per_span+D("1.160119797")+D(".002")*683)
    for n, g, new_n, new_g, old_work, new_work, expected, slower in BILLS:
        increment = (D(new_work)-D(old_work)-discount*(new_n-n))/1000
        increment += D("1.05")*(new_g-g)*1048576*D(".005451383687508")
        delta = (saved-reserve)*149*new_n-60*new_g-86400-238*D("2915382.957012")
        delta -= initial*(new_n-n)+repeat*(new_g-g)
        result = [(delta-r*increment)/year for r in (1, D("1.05"))]
        assert [round(x, 8) for x in result] == [D(expected), D(slower)]
        print("Independent nominal and slow differences", *(round(x, 9) for x in result))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    verify()
    with localcontext() as context:
        context.prec = 55
        independent()
