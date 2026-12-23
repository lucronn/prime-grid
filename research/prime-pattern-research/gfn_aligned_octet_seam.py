"""Cheap first gate for retiming only the first half of each held field."""

from decimal import Decimal as D

import gfn_aligned_octet_reuse as work
from gfn_aligned_octet_rootsets import REQUESTS, root_offsets
from gfn_aligned_octet_tile_price import BARRIER, HALF_WEIGHT, ROOT_DEBIT, paths, tile_paths


HELD, TASKS = work.HELD, work.TASKS
NEEDED = set(range(HELD+1, TASKS, 2))
LATE = set(range(HELD, TASKS, 2))
# Nominal minimum-placement headroom with all 42 middle instructions credited.
# Round down a further microsecond per million from the printed break-even value.
ROOM = ROOT_DEBIT-D("103.051301")


def move(original):
    first, second, *later = original
    assert not any(first[1:]+second[1:])
    preload = [j for j in first[0]+second[0] if j not in LATE]
    assert len(preload) == 33 and NEEDED <= set(preload)
    # Leave an empty placeholder for the compressed trace's epoch-two seam.
    plan = [([], [], []), (preload, [], []), *later]
    inv, c, fwd = plan[-3]
    assert not inv and c[0] == HELD-22 and len(fwd) <= 18
    plan[-3] = (sorted(LATE), c, fwd)
    return plan


def score(plan, a):
    weights = paths(a)
    total = 2*weights["entry"]
    epochs = 0
    complete = [0]*TASKS
    carried = 0
    for inv, carry, fwd in plan:
        if not (inv or carry or fwd):
            continue
        assert len(inv)+len(fwd) <= 40
        assert len(set(inv+carry+fwd)) == len(inv+carry+fwd)
        upper = [weights["idleC"]]*40
        if carry:
            assert carry == list(range(carried*22, carried*22+22))
            if not carried:
                assert all(complete[j] == 1 for j in NEEDED)
            upper[8:] = [weights["C" if carried else "B"]]*32
            carried += 1
        for required, tasks in enumerate((inv, carry, fwd)):
            for task in tasks:
                assert complete[task] == required
                complete[task] += 1
        lower = [weights["F"]]*len(fwd)+[weights["I"]]*len(inv)
        lower.extend([weights["idleI"]]*(40-len(lower)))
        total += max(x+y for x, y in zip(lower, upper, strict=True))
        epochs += 1
    assert complete == [3]*TASKS and carried == 128
    return total, epochs


def debit(plan):
    trace = work.trace_for(plan, False)
    count = 11*len(root_offsets())
    usable = 224*512-count
    data = sum(work.lru.compressed(trace, 512, usable//512))
    roots = count*(1+REQUESTS//(usable+1))
    excess = data+roots-int((360.140625-176)*32768)
    return D(excess)/10000  # Each 32-byte sector is .0001 us at 320 GB/s.


def study():
    passed = []
    for r in range(7, 11):
        for reserve in (False, True):
            base = work.make_plan(r, reserve)[0]
            short = move(base)
            for j in sorted(NEEDED):
                broken = short.copy()
                broken[1] = ([x for x in short[1][0] if x != j], [], [])
                broken[-3] = (short[-3][0]+[j], *short[-3][1:])
                try:
                    score(broken, 1)
                except AssertionError:
                    continue
                raise AssertionError("missing seam accepted")
            for current in (base, short):
                delta = []
                for a in (1, 3):
                    h, epochs = score(current, a)
                    delta.append((tile_paths(paths(a))-h)*HALF_WEIGHT+(146-epochs)*BARRIER)
                assert delta[0] == delta[1]
                charge = debit(current)
                full = ROOM+delta[0]-charge
                quarter = ROOM+delta[0]-charge/4
                if current is base:
                    prior = delta[0]
                else:
                    assert abs(delta[0]-prior-(894*HALF_WEIGHT+BARRIER)) < D("1e-20")
                print(r, int(reserve), int(current is short), epochs,
                      *(round(x, 6) for x in (delta[0], charge, full, quarter)))
                if full > 0:
                    passed.append((r, reserve, current is short))
    print("Advance", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable lifetime checks")
    study()
