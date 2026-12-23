"""Stress the seven-word shift profile against the two archived T4 timing panels."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
import json

from gfn_aligned_price import PRICES
from gfn_discovery import INTERVALS, MIXED, PLAIN
from gfn_discovery_direct_price import ARMS, HIGH, LOW, TRAFFIC, price, retimed, seam
from gfn_ring_materialization import ARCHIVE, sustained


def receipt_rates():
    """Per-half mean and componentwise peak before taking the price envelope."""
    samples = [[], []]
    for point, (attempt, digest) in ARCHIVE.items():
        folder = sustained.parser.RACE/("cuda-gfn-ring-sustained-"+point)/attempt
        archive = (folder/"report.json").read_bytes()
        assert sha256(archive).hexdigest() == digest
        lines = json.loads(archive)["trial"].splitlines()
        assert len(lines) == 689 and lines[-1] == "PASS RING SUSTAINED"
        elapsed = D(0)
        for phase, length in enumerate(price.SLICES):
            rounds = []
            for cycle in range(14, 20):
                prefix = f"REPLAY {cycle} {phase} {12*length} "
                start, = [i+1 for i, line in enumerate(lines) if line.startswith(prefix)]
                v = paired = ordinary = D(0)
                for j, line in enumerate(lines[start:start+12]):
                    tag, part, _, n, o, p, t, q = line.split()
                    assert tag == "CROSS" and int(part) == j and int(n) == length
                    ordinary += D(o)
                    v += D(t)
                    paired += min(D(p), D(q))
                elapsed += length*v
                rounds.append((v/12, paired/12, ordinary/12))
            for k in (0, 3):
                half = [row[:2] for row in rounds[k:k+3]]
                for name, op in (("mean", lambda x: sum(x)/3), ("peak", max)):
                    v, paired = (op(x) for x in zip(*half, strict=True))
                    floor = PRICES[1][phase+1]
                    assert paired < floor
                    samples[phase].append((v, floor/paired, point, k+14, name))
            seam_ms = sum(o-v for v, _, o in rounds)*length/(6*(length-1))
            assert 0 < seam_ms < 1
            print(point, "phase, measured ms and inferred seam ms", phase,
                  round(sum(v for v, _, _ in rounds)/6, 9), round(seam_ms, 9))
        print(point, "pooled us", round(elapsed*1000/4680, 9))
        if point == "one":
            assert round(elapsed*1000/4680, 3) == price.STEP
    return samples


def replay_rates(samples, gain, endpoint):
    """Apply a common microsecond change on each historical device before repricing."""
    rates, labels = [], []
    for phase, n in enumerate(price.SLICES):
        change = ((n-1)*gain-endpoint)/(1000*n)
        options = [((v-change)*factor, (point, start, name, kind))
                   for v, ratio, point, start, name in samples[phase]
                   for kind, factor in (("absolute", 1), ("transfer", ratio))]
        assert len(options) == 16
        rate, label = max(options)
        rates.append(rate)
        labels.append(label)
    return rates, labels


def profiles():
    plan = seam.move(seam.work.make_plan(10, True)[0])
    weights = dict(entry=294, I=897, F=899, C=475, B=493, idleI=23, idleC=13)
    trial = retimed(plan, weights)
    assert trial == 189218 and sum(bool(i or c or f) for i, c, f in plan) == 142
    # The first two extra inverse sites tie the forward path. A further
    # increase changes which lower half sets the peak in 126 epochs.
    for delta in (1, 2, 3, 70, 71, 100):
        inverse = retimed(plan, dict(weights, I=weights["I"]+delta))
        assert inverse-trial == 14*delta+126*max(0, delta-2)
    charged = price.HALF_WEIGHT*trial
    work = price.HALF_WEIGHT*(price.REFERENCE["minimum"]-trial)
    internal = work-12*price.BARRIER-TRAFFIC
    print("Trial work, gross cut, net cut us", *(round(x, 9) for x in (charged, work, internal)))
    return charged, work, internal


def extra_exits(jobs, retries):
    """Upper bound the rounding of fractional short slices at protected stops."""
    span = price.carry.SPAN
    # Every eligible modulus has at least this many complete all-mixed spans.
    minimum = 332_192_506
    full = (minimum-price.PLAIN)//span
    assert full == 298 and INTERVALS == 318 and MIXED % 33 == 0
    segments = (span+PLAIN-1)//PLAIN
    assert segments == 683 and (span+MIXED-1)//MIXED+1 < segments
    # One opening partial per full mixed span, one per protected segment
    # elsewhere, and a possible extra split where the multiplier phase changes.
    primary = full+(INTERVALS-full)*segments+1
    return (jobs*primary+retries*segments)/(10**6*price.YEAR)


def campaign():
    samples = receipt_rates()
    observed, labels = replay_rates(samples, 0, D(0))
    assert [round(x, 9) for x in observed] == list(price.V_RATES[1:])
    print("Transferred rates and binding windows", *(round(x, 12) for x in observed), labels)
    charged, work, internal = profiles()
    # Standalone inverse changed from 1025 to 1041. Credit no exit carry reduction.
    inverse_exit = 16*price.PLANES*price.STEP/price.WORK
    endpoint = price.ENDPOINT+inverse_exit
    print("Standalone inverse and total endpoint us", round(inverse_exit, 9), round(endpoint, 9))
    # Relative encoded distance per visit on a different matched sm_75 build.
    penalty = D(321721512)*134402568/(130031784*307902952)-1
    differential = D("2.055690")-price.BARRIER
    print("Foreign distance stress %, extra delay us for 12 or 141 waits",
          round(100*penalty, 7), 12*differential, 141*differential)
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*price.FEE/price.YEAR
    moment = price.fourth_ceiling(price.LIVE)
    mixed, overhead, retry, fixed = price.proof_cost(LOW, HIGH, D("18.919517"))
    for density, jobs, target, budget in ARMS:
        score, starts, _ = price.supply_score(jobs, price.PROBABILITY*density*bits, moment)
        assert score-D("6e-37") >= target
        spans = D("1.05")*starts
        nm, np = jobs*mixed, jobs*price.PLAIN+spans*price.carry.SPAN
        other = (jobs*overhead+starts*retry+fixed+3*86400)/price.YEAR+price.EARLY
        end = (D(nm)/33+np/32)/(10**6*price.YEAR)
        inside = (nm+np)/(10**6*price.YEAR)-end
        bridge = (318*jobs+spans)*1367/(1000*price.YEAR)
        print("Density, T4-years per internal us, slice us, bridge ms each", density,
              *(round(x, 9) for x in (inside, end, bridge)))

        def years(rates):
            m, p = rates
            assert 0 < m < p
            return other+late+(nm*m+np*p)/(1000*price.YEAR)

        baseline = years(price.V_RATES[1:])
        cut = (baseline-budget+endpoint*end)/inside
        slack = internal-cut
        projected = years(price.new_rates((internal, internal), 0))+inverse_exit*end
        assert abs(budget-projected-inside*slack) < D("1e-40")
        print("Conservative years, saved %, speedup", round(projected, 6),
              round(100*(1-projected/budget), 8), round(budget/projected, 8))
        print("Full fee, uniform step cut %, required net internal us, retained work cut %",
              round(100*(baseline-budget)/(baseline-other-late), 8), round(cut, 8),
              round(100*(1-slack/work), 8))
        inverse = (slack/price.HALF_WEIGHT+252)/140
        assert inverse > 2
        print("Remaining internal us, peak inflation %, carry units, inverse units, wait us, exit ms",
              *(round(x, 8) for x in (slack, 100*slack/charged,
                slack/(128*price.HALF_WEIGHT), inverse, slack/141, slack*inside/(1000*end))))
        print("Extra wait and 1 ms exit prices, years and margin")
        for extra in (D(0), 12*differential, 141*differential):
            cost = projected+extra*inside+1000*end
            print(extra, round(cost, 6), round(budget-cost, 6))
        print("Maximum extra exit ms with changed 141 waits, foreign distance stress years",
              round((slack-141*differential)*inside/(1000*end), 6),
              round(projected+charged*penalty*inside, 6))
        extra = extra_exits(jobs, spans)
        # Stress every extra cut with 1 ms lost V reuse plus a lost trial
        # boundary gain and its address debit. Split the remaining allowance
        # over the enlarged exit count.
        for waits in (D(0), 141*differential):
            remaining = (slack-waits)*inside-extra*(1000+internal-waits+endpoint)
            print("Rounding stress, added exits, allowance ms, margin at 1 ms",
                  round(extra*10**6*price.YEAR), round(remaining/((end+extra)*1000), 6),
                  round(remaining-1000*(end+extra), 6))

        def replay(gain):
            rates, active = replay_rates(samples, gain, endpoint)
            assert active == labels
            return years(rates)

        # The same line maximizes each envelope at both ends. It therefore
        # maximizes throughout, so linear interpolation gives the crossing.
        before, after = replay(D(0)), replay(internal)
        assert before > budget > after
        need = internal*(before-budget)/(before-after)
        assert abs(replay(need)-budget) < D("1e-40")
        print("Replay before transfer: required internal us, projected T4-years",
              round(need, 8), round(after, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with localcontext() as context:
        context.prec = 60
        campaign()
