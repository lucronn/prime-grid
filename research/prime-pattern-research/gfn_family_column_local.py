"""Which grid handoffs can a split carry omit on the deployed column order?

Every variable inverse contributes to each v[j] and every variable forward
consumes each v[j] in the existing recover -> project -> emit graph. Preserve
the iteration and the unique producer/consumer CTA of each column word. Carry
work can move, split across residues, digits and blocks, or be buffered across
iterations. Communication between CTAs requires a retained grid handoff.
Additional inter-block signaling, repeated columns and a different arithmetic
graph are outside this model.
"""

from collections import Counter
from fractions import Fraction

from gfn_family_column_waves import assign, delays, order, parity, SELECT


def coefficients():
    """Verify the two dense maps and the intervening scales at d = 484.

    For any eligible plan the same nonzero tests follow from the coprime
    field products in Plan.__init__, nonzero field scales and k <= 13.
    """
    variable = [parity.VARIABLE[i] for i in (0, 1, 10, 16, 21)]
    plan = parity.Plan(variable, list(parity.PRIMES[:6]), 484, Counter())
    assert len(plan.matrix) == 6 and len(plan.cofactors) == 6
    for q, row in zip(plan.fixed, plan.matrix, strict=True):
        assert len(row) == 5 and all(word % q for word in row)
        assert plan.radix % q
    for q, _, _, scale in plan.fields[:5]:
        for multiplier in (1, 3):
            assert all((multiplier*parity.R*scale*x) % q for x in plan.cofactors)
    body = parity.carry()
    for expression in ("paired<5>(x,plan.first[j],common)",
                       "W(I(x.p[j])*plan.radix[j])+W(previous[j])",
                       "v[j] = word;", "paired<8>(x.terms,plan.output[i],common)"):
        assert body.count(expression) == 1


def windows(rows):
    """Count the latest input and earliest output owners at a common digit."""
    clean = [[word & ~SELECT for word in row] for row in rows]
    carries, _ = order.schedule(clean)
    assert all(group == carries[0] for group in carries)
    owners = {}
    for epoch, row in enumerate(clean):
        for block, word in enumerate(row):
            job = order.half_field(word)
            if job is not None:
                tile, part = divmod(job, 22)
                field, half = divmod(part, 2)
                owners[word & 3, tile, half, field] = epoch, block
    assert len(owners) == 5632
    hist = Counter()
    constrained = Counter()
    for tile, middle in enumerate(carries[0]):
        for half in (0, 1):
            inputs = {block for field in range(5)
                      for epoch, block in [owners[2, tile, half, field]] if epoch == middle-1}
            outputs = {block for field in range(5)
                       for epoch, block in [owners[1, tile, half, field]] if epoch == middle+1}
            hist[len(inputs), len(outputs)] += 1
            if (tile, half) == (127, 1):
                assert not inputs  # The odd halves are already available for bootstrap.
                continue
            assert len(inputs) >= 3 and len(outputs) == 5
            # For any single owner there is a foreign producer and a foreign
            # consumer. Thus both cuts are required, including after a split.
            for owner in range(40):
                assert inputs - {owner} and outputs - {owner}
            constrained[middle] += 1
    assert hist == {(5, 5): 127, (4, 5): 28, (3, 5): 100, (0, 5): 1}
    assert len(constrained) == 128 and constrained.total() == 255
    assert {cut for middle in constrained for cut in (middle, middle+1)} == set(range(1, 142))
    return hist, constrained


def copy_floor(constrained):
    """Minimize the affected halves when dropping exactly r handoffs.

    Removing both cuts of one window is impossible even with repeated v's.
    With a single cut, every copy needs a foreign input, so must follow that
    cut. It can then reach only its own CTA. Five distinct destination CTAs
    require at least five copies of every v[j] at each digit of the half.
    """
    costs = {(0, False): 0}
    for cut in range(1, 142):
        following = {}
        for (dropped, previous), cost in costs.items():
            for omit in (False, True):
                if previous and omit and constrained[cut-1]:
                    continue
                key = dropped+omit, omit
                extra = constrained[cut-1]+constrained[cut] if omit else 0
                if key not in following or cost+extra < following[key]:
                    following[key] = cost+extra
        costs = following
    minima = {}
    for (dropped, _), cost in costs.items():
        minima[dropped] = min(cost, minima.get(dropped, cost))
    assert minima[0] == 0 and all(v > 0 for k, v in minima.items() if k)
    return {count: halves*4*6*512*16 for count, halves in minima.items()}


def capacity():
    """A separate relaxation allows arbitrary column retiming and carry splits.

    Each of the 32 upper groups has 512 lanes with at most one digit per
    lane per iteration in each direction. A neighbor with a grid handoff
    therefore supplies at most 22 column jobs of immediate reuse. Without
    that handoff, a job can immediately reuse at most 512 of its 8192 words
    through the local upper lanes processing its own field. No duplicated
    reads, writes or earlier staging of words counted as immediate reuse.
    """
    local = Fraction(512, 8192)
    across = 32*512*11 // 8192
    assert across == 22
    # For every split of 40 potential slots between inverse and forward,
    # check the price of each missing neighboring grid handoff. Vacant
    # slots can be assigned either direction to relax the bound.
    loss = (40-across)*(1-local)
    for left in ("grid", "local", "end"):
        for right in ("grid", "local", "end"):
            penalty = {"grid": 0, "local": loss, "end": 40-across}
            for inv in range(41):
                immediate = 0
                for kind, jobs in ((left, 40-inv), (right, inv)):
                    if kind == "grid":
                        immediate += min(jobs, across)
                    if kind == "local":
                        immediate += jobs*local
                assert immediate <= 40-penalty[left]-penalty[right]
    # Two endpoints, two neighboring sides per replacement, 48 idle slots.
    fixed = 2*(40-across)-(142*40-5632)
    assert fixed == -12 and 2*loss == Fraction(135, 4)
    return [max(0, fixed + 2*loss*dropped) for dropped in range(142)]


def study():
    coefficients()
    rows = [assign(row) for row in order.words(parity.kernel.table())]
    long = delays(rows, ())
    assert long == 467
    hist, constrained = windows(rows)
    bounds = copy_floor(constrained)
    print("Distinct input/output CTA counts by half", sorted(hist.items()))
    print("One projection copy, necessary grid handoffs", 141)
    print("Reconstruction allowed, maximum cuts under the window constraints", max(bounds))
    for count in (1, 12, 14, 49, 61):
        print("Cuts, extra projected words, percent of original", count, bounds[count],
              round(100*bounds[count]/(6*2**21), 6))
    losses = capacity()
    assert max(i for i, cost in enumerate(losses) if cost <= long) == 14
    print("Retimed delayed job floors at 14, 15, 49, 61 cuts",
          [float(losses[i]) for i in (14, 15, 49, 61)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable ownership and capacity checks")
    study()
