"""Price cooperative column/carry jobs at the busiest block in each epoch.

Pass critical() a staged folder, seven per-warp role vectors and the full
one-poll resident vector. Each vector is (visits, IMMA, IMAD.HI, spacing,
wait sites). Count setup, loop and grid instructions as supplied. Only the
concurrent jobs are replaced by forty copies of the highest block charge.
This is a static sensitivity calculation, not a device timing.
"""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from struct import pack

from gfn_discovery_parity_work import role_counts
from gfn_family_column import MAPPED_TABLE, REMAPPED
from gfn_family_ordinal_link import rows
from gfn_family_square_plain_cost import peaks


@dataclass(frozen=True)
class BarrierCost:
    summed: int
    critical: int
    ideal: int
    leaders: tuple[frozenset[int], ...]


def prices(vector):
    visits, matrix, high, spacing, waits = vector
    assert min(vector) >= 0 and matrix + high <= visits and waits <= visits
    return dict(unit=visits, matrix2=visits + matrix, both2=visits + matrix + high,
                spacing=spacing, waits=waits)


def critical(folder, roles, total):
    """Apply each instruction price before selecting the heaviest block."""
    blocks = rows((Path(folder) / MAPPED_TABLE).read_text())
    assert len(blocks) == 40 and all(len(row) == 143 for row in blocks)
    image = b"".join(pack("<143I36x", *row) for row in blocks)
    assert sha256(image).hexdigest() == REMAPPED
    jobs = [row[:-1] for row in blocks]
    epochs = list(zip(*jobs, strict=True))
    weights = role_counts(jobs)
    assert weights.pop("entry") == 1280
    weights["seed"] = weights.pop("B") // 16
    weights["skip"] = 15 * weights["seed"]
    assert weights["seed"] == 32 and weights.total() == 142 * 1280
    assert weights.keys() == roles.keys()

    costs = {key: prices(value) for key, value in roles.items()}
    result = {}
    for metric, summed in prices(total).items():
        cost = {role: values[metric] for role, values in costs.items()}
        work = sum(weights[k] * v for k, v in cost.items())
        overhead = summed - work
        assert overhead >= 0
        columns = (16 * cost["idleI"], 16 * cost["F"], 16 * cost["I"])
        carry = [16 * cost["C"]] * 128
        carry[0] = cost["seed"] + 15 * cost["skip"]
        leaders = []
        largest = 0
        for epoch in epochs:
            loads = []
            for word in epoch:
                tile = word >> 24
                upper = 16 * cost["idleC"] if tile == 255 else carry[tile]
                loads.append(columns[word & 3] + upper)
            maximum = max(loads)
            leaders.append(frozenset(i for i, x in enumerate(loads) if x == maximum))
            largest += maximum

        # Independent replay also pairs opposite sorted job costs. This is a
        # lower bound ignoring field-bank constraints, not a launch schedule.
        checked, peak, floor, _ = peaks(epochs, costs, costs, metric)
        assert (checked, peak) == (work, largest)
        assert work <= 40 * floor <= 40 * largest
        result[metric] = BarrierCost(summed, overhead + 40 * largest,
                                     overhead + 40 * floor, tuple(leaders))
    return result


def compare(profiles):
    """Compare full limiting-block sets to S, distinguishing partially shared ties."""
    baseline = profiles["S"]
    for arm, profile in profiles.items():
        assert profile.keys() == baseline.keys()
        for metric, trial in profile.items():
            old = baseline[metric]
            pairs = list(zip(old.leaders, trial.leaders, strict=True))
            changed = sum(left != right for left, right in pairs)
            disjoint = sum(left.isdisjoint(right) for left, right in pairs)
            print(arm, metric, "sum, peak, unrestricted floor", trial.summed,
                  trial.critical, trial.ideal, "peak saved vs S", old.critical-trial.critical,
                  "changed, disjoint leader sets", changed, disjoint)
