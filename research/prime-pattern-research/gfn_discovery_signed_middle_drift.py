"""Measure order and elapsed-time sensitivity on a verified three-arm power trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from gfn_discovery_signed_middle_receipt import ORDERS, SCORED, STEPS, read
from gfn_discovery_signed_middle_t4 import Trial
import gfn_t4


def balanced_weights(pairs):
    """Cancel separate linear changes per block and a common quadratic in time."""
    relative = []
    curvature = []
    for block in range(3):
        left, right = pairs[2*block:2*block+2]
        dx, dy = (b-a for a, b in (left, right))
        if dx*dy >= 0:
            raise ValueError("The two comparisons must be in opposite orders")
        w = dy/(dy-dx)
        relative.extend((w, 1-w))
        curvature.append(w*dx*sum(left)+(1-w)*dy*sum(right))

    # Closest block weights to the uniform vector in squared Euclidean norm.
    mean = sum(curvature)/3
    centered = [z-mean for z in curvature]
    norm = sum(z*z for z in centered)
    adjustment = mean/norm if mean else D(0)
    weights = [w*(D(1)/3-adjustment*centered[i//2]) for i, w in enumerate(relative)]
    if min(weights)<=0 or abs(sum(weights)-1)>D("1e-40"):
        raise ValueError("No positive balanced contrast at these midpoints")
    for start in (0, 2, 4):
        residual = sum(weights[i]*(pairs[i][1]-pairs[i][0]) for i in (start, start+1))
        assert abs(residual)<D("1e-35")
    second = sum(w*(b*b-a*a) for w, (a,b) in zip(weights, pairs, strict=True))
    assert abs(second)<D("1e-30")
    return weights


def geometric_saving(ratios, weights):
    change = sum(w*r.ln() for r, w in zip(ratios, weights, strict=True))
    return 100*(1-change.exp())


def controls():
    stream = "".join(ORDERS[r] for r in SCORED)
    for arm in "KME":
        slots = [i for i, a in enumerate(stream) if a==arm]
        assert sum(slots)==51 and sum(i*i for i in slots)==595
        assert sorted(i%3 for i in slots)==[0,0,1,1,2,2]
    for arm in "ME":
        for perturb in (0, 1):
            def time(i, a):
                slot = 3*i+ORDERS[i+2].index(a)
                return D(slot*6500+perturb*((31*slot*slot+14*slot)%283))/1000

            pairs = [(time(i,"K"),time(i,arm)) for i in range(6)]
            weights = balanced_weights(pairs)
            if not perturb:
                assert max(weights)-min(weights)<D("1e-40")
            ratios = []
            for i, (a,b) in enumerate(pairs):
                slope = D(i//2-1)/100
                ratios.append(D(".994")*(slope*(b-a)+(b*b-a*a)/10000).exp())
            assert abs(geometric_saving(ratios,weights)-D(".6"))<D("1e-40")
    print("Position moments and perturbed-clock controls passed")


def diagnostics(report):
    rows, boundaries, _, _ = read(report)
    times = {}
    for line in report["trial"].splitlines():
        if line.startswith("TIMED "):
            _, r, arm, gpu, host, mid = line.split()
            key = int(r), arm
            assert rows[key]==(D(gpu),D(host))
            times[key] = D(mid)/1000
    steps = STEPS*len(SCORED)
    for arm in "KME":
        gpu, host = (sum(rows[r,arm][i] for r in SCORED) for i in (0,1))
        total = host+sum(sum(boundaries[r,arm]) for r in SCORED)
        print(arm, "GPU, host, inclusive host ms, GPU ms/step",
              gpu, host, total, round(gpu/steps,9))
    for arm in "ME":
        pairs = [(times[r,"K"],times[r,arm]) for r in SCORED]
        weights = balanced_weights(pairs)
        print(arm, "weights", *(round(w,8) for w in weights))
        for i, clock in enumerate(("GPU", "host")):
            relative = [rows[r,arm][i]/rows[r,"K"][i] for r in SCORED]
            raw = geometric_saving(relative, [D(1)/len(SCORED)]*len(SCORED))
            weighted = geometric_saving(relative,weights)
            print(arm, clock, "equal log and time-balanced savings %",
                  round(raw,8), round(weighted,8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable timing and source checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        controls()
        if args.verify:
            from mersenne_guarded_replay import RACE

            runner = gfn_t4.supervisor(Trial)
            folder = runner.latest(RACE/("cuda-"+Trial.name),args.verify)
            with redirect_stdout(None):
                result = gfn_t4.inspect_run(folder,runner)
            diagnostics(result)
