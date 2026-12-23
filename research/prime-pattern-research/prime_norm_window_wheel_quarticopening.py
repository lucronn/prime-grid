"""Select opening sieve depths with unchanged screening and proof score floors."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticflow as flow
import prime_norm_window_wheel_quarticfrontier as frontier


queue = flow.queue
limb = flow.limb
PAIRS = [(372509, 351844), (372423, 351620), (736539, 695781), (1834693, 1733132),
         (3282747, 3101157), (5777212, 5457038), (1749630, 1652745), (2784491, 2630177)]


def totals():
    # verify() only reads sums within the eight fixed intervals. Place each
    # interval total at its endpoint. Never use these as per-bin observations.
    by_end = [0]*queue.ENDS[-1]
    previous = deep = shallow = 0
    for i, (a,b) in enumerate(PAIRS):
        if not i or queue.DEPTHS[i] != queue.DEPTHS[i-1]:
            previous = 0
        by_end[queue.ENDS[i]-1] = a-previous
        previous = a
        assert b*18 >= D(".9")*17*a
        if i == len(PAIRS)-1 or queue.DEPTHS[i] != queue.DEPTHS[i+1]:
            shallow += a
            deep += b
    assert sum(by_end) == shallow == 9306635 and deep == 8790679
    return by_end


def price_inputs():
    with redirect_stdout(None):
        sample = frontier.receipts()
        prior = limb.prior_charge()
    rate = round(sample[0]["limb"]*flow.SECOND/100)*100
    assert D(rate)/flow.SECOND == D(".012629118549")
    return sample,prior,rate


def charges(inputs, percent):
    (rates,build,setup),prior,rate = inputs
    current = rate*(100-percent)//100
    scenario = dict(rates,limb=D(current)/flow.SECOND)
    _,fixed,slot = limb.charges((scenario,build,setup),prior)["limb"]
    return current,fixed,slot


def plans(shallow, floors):
    for first in range(50,57):
        for second in range(max(54,first+1),60):
            plan = queue.FROZEN.copy()
            for i,k in enumerate((first,second)):
                quota = 92*153*PAIRS[i][0]//(1000*k)
                assert k*quota <= D("16.2")*PAIRS[i][1]
                plan[i] = (k,queue.ENDS[i],quota,quota)
            k,end,slots,quota = plan[-1]
            for extra in range(0,quota-slots-plan[-2][2]+1,32):
                plan[-1] = (k,end,slots+extra,quota)
                scores = frontier.scores(plan,shallow,PAIRS)
                if all(x >= y for x,y in zip(scores,floors,strict=True)):
                    yield (first,second),plan,scores,extra
                    break


def services(plan):
    counts, generation, squares = [], [], []
    for depth,end,slots,_ in plan:
        limit = 2**depth
        counts.append(ceil(limit/(D(limit).ln()-D("1.1"))))
        generation.append(5*limit)
        squares.append(slots*(4*queue.q.last(end-1)-1))
    return counts,generation,squares


def quote(plan, ns, cost):
    counts,generation,squares = services(plan)
    rate,fixed,slot = cost
    n = sum(row[2] for row in plan)
    _,lower,(delay,cpu,mask,joined,calls) = flow.schedules(ns,rate,counts,generation,squares)
    serial = (fixed+slot*n)*flow.SECOND
    finish = (delay+sum(squares)*rate+serial)/flow.YEAR
    # Reconstruct physical pass durations from call records and the old
    # single-interval price, independent of the backward cut recursion.
    stages = [g*flow.TICKS+fee for fee,g in zip(flow.fees(mask,counts),generation,strict=True)]
    for (left,right),amount in calls.items():
        width = (queue.ENDS[right]-(queue.ENDS[left-1] if left else 0))*4096
        stages[left] += amount*(10000+ns*width)*flow.TICKS
    elapsed = host = 0
    for stage,work in zip(stages,squares,strict=True):
        host += stage
        elapsed = max(host,elapsed)+rate*work
    assert host == cpu and elapsed == delay+sum(squares)*rate
    assert (elapsed+serial)/flow.YEAR == finish
    return finish,cpu/flow.YEAR,mask,joined,delay-lower,n,sum(squares),calls


def affine_floor(plan, cost):
    """Bound accumulated setup savings by affine functions of the opening delay."""
    counts,generation,squares = services(plan)
    rate,fixed,slot = cost
    widths = [int(w*queue.CLOCK*flow.TICKS) for w in queue.WIDTH]
    work = [rate*n for n in squares]
    setup = flow.SETUP
    best = None
    for mask in range(128):
        costs = [g*flow.TICKS+d for g,d in zip(generation,flow.fees(mask,counts),strict=True)]
        base = flow.cuts(counts,widths,costs,work,setup)
        # Each (a,b,c) represents (a*delay+b)/c with positive a and c.
        lines = [(1,0,1)]
        required = 0
        for i,cut in enumerate(base):
            required = max(required,max((c*cut-b+a-1)//a for a,b,c in lines))
            if best is not None and required >= best:
                break
            if mask & (1 << i):
                width = widths[i+1]
                capped = [(a,b+c*setup*counts[i],c) for a,b,c in lines]
                budget = [(a*(width+setup), b*(width+setup)-c*setup*cut, c*width)
                          for a,b,c in lines]
                lines = capped+budget
            if i == 1:
                both = widths[1]+widths[2]
                lines.append((both+setup,setup*(counts[1]*both-base[0]),both))
        if best is None or required < best:
            best = required
    serial = (fixed+slot*sum(row[2] for row in plan))*flow.SECOND
    return (best+sum(work)+serial)/flow.YEAR


def simple_calls(plan, cost):
    counts,generation,squares = services(plan)
    rate,fixed,slot = cost
    n = counts[2]
    assert counts[2:6] == [n]*4
    ranges = [[],[],[(0,counts[1])],[(n-22*n//92,n)],[(0,9*n//92)],
              [(n-10*n//92,n)],[],[],[]]
    widths = [int(w*queue.CLOCK*flow.TICKS) for w in queue.WIDTH]
    work = [rate*s for s in squares]
    costs = [g*flow.TICKS+d for g,d in zip(generation,flow.fees(30,counts),strict=True)]
    delay,prefix,calls,_ = flow.replay_spans(ranges,counts,widths,costs,work,flow.SETUP)
    assert delay == prefix[0] and max(j-i for i,j in calls) == 1
    print("Independent schedule, cut years",
          [round((t-sum(work[:i]))/flow.YEAR,6) for i,t in enumerate(prefix)])
    print("Independent schedule CPU years",round(prefix[-1]/flow.YEAR,6))
    for first in (0,counts[1]//2,counts[1]-1,counts[1]):
        for upper in (first,n-22*n//92-1,n-10*n//92,n):
            subset = [min(first,counts[0]),first]+[upper]*4+counts[6:]
            _,early,_,_ = flow.replay_spans(ranges,subset,widths,costs,work,flow.SETUP)
            assert all(a <= b for a,b in zip(early,prefix,strict=True))
    return calls


def measure(winner, cost, calls):
    rate,fixed,slot = cost
    used = set()
    for seed in (*queue.SEEDS,*range(20261220560,20261220576),*range(20261220601,20261220665),
                 *range(20261220681,20261220685)):
        depths = queue.DEPTHS if seed in (*queue.SEEDS,20261220681,20261220682) else (56,60)
        if seed in (20261220683,20261220684):
            depths = [k-1 for k in queue.DEPTHS]
        used.update(queue.even.draw(depths,seed))
    with TemporaryDirectory(prefix="opening-") as folder:
        for plan,windows,seeds in (
            (queue.FROZEN,queue.physical_calls(limb.MASK),(20261221410,20261222410)),
            (winner,calls,(20261223410,20261224410)),
        ):
            depths = [row[0] for row in plan]
            samples = queue.timing_samples(Path(folder),limb.MASK,depths=depths,seeds=seeds,exclude=used)
            for seed in seeds:
                used.update(queue.even.draw(depths,seed))
            counts,generation,squares = services(plan)
            stages = [g*flow.TICKS+d for g,d in zip(generation,flow.fees(30,counts),strict=True)]
            fractions = []
            for (i,j),amount in sorted(windows.items()):
                budget = queue.SETUP+queue.CLOCK*sum(queue.WIDTH[i:j+1])
                fractions.extend(t/budget for t in samples[i,j])
                peak = max(samples[i,j])
                if (i,j) == (1,2):
                    peak = max(peak,max(samples[2,2]))
                stages[i] += amount*(queue.SETUP+peak)*flow.TICKS
            cpu = gpu = 0
            for stage,units in zip(stages,squares,strict=True):
                cpu += stage
                gpu = max(cpu,gpu)+units*rate
            serial = (fixed+sum(row[2] for row in plan)*slot)*flow.SECOND
            print("Depths, counts, peak budget fraction, misses, peak CPU and elapsed",
                  depths[:2],len(fractions),round(max(fractions),6),sum(x>1 for x in fractions),
                  round(cpu/flow.YEAR,5),round((gpu+serial)/flow.YEAR,5))
            print("Peak measured ns",[(i+1,j+1,max(samples[i,j])) for i,j in sorted(windows)])


def main(rebuild, physical):
    shallow = totals()
    floors = frontier.scores(queue.FROZEN,shallow,PAIRS)
    assert tuple(round(x,12) for x in floors) == tuple(map(D,(
        ".500083250743", ".500073273760", ".500073959791")))
    if rebuild:
        _,actual,deep = frontier.census()
        assert list(frontier.prefixes(actual,deep)) == PAIRS
        assert frontier.scores(queue.FROZEN,actual,PAIRS) == floors
        print("Rebuilt census and scores matched",PAIRS)
    inputs = price_inputs()
    base = charges(inputs,0)
    prices = {}
    offers = {}
    for key,plan,scores,extra in plans(shallow,floors):
        result = quote(plan,queue.CLOCK,base)
        prices[key] = result
        offers[key] = (plan,scores,extra)
    count = sum(a < b for a in range(50,57) for b in range(54,60))
    print("Feasible, tried, original floors",len(prices),count,*(round(x,15) for x in floors))
    assert offers[52,56][0] == queue.FROZEN
    assert len(prices) == count
    print("Extra 32-slot blocks",Counter(value[2]//32 for value in offers.values()))
    best = min(prices,key=lambda key:(*prices[key][:2],key))
    for first in range(50,57):
        choices = [key for key in prices if key[0] == first]
        if choices:
            pick = min(choices,key=lambda key:(*prices[key][:2],key))
            print("Opening, extra slots, elapsed, CPU, mask",pick,offers[pick][2],
                  *(round(y,5) for y in prices[pick][:2]),prices[pick][2])
    lower = {key:affine_floor(data[0],base) for key,data in offers.items()}
    assert all(lower[key] <= prices[key][0] for key in prices)
    assert lower[best] == prices[best][0] and min(lower,key=lower.get) == best
    print("Three leading affine floors",sorted((round(y,8),k) for k,y in lower.items())[:3])
    winner,scores,extra = offers[best]
    assert best == (54,55) and extra == 32
    simple = simple_calls(winner,base)
    if physical:
        measure(winner,base,simple)
    years,host,mask,joins,gap,slots,squares,calls = prices[best]
    print("Winner",best,"extra",extra,"mask",mask,"joins",joins,"relaxation gap ticks",gap)
    print("Plan",winner)
    print("Physical calls",sorted(calls.items()))
    print("Scores",*(round(x,15) for x in scores))
    for change in ({"rate":D(".99")},{"thinning":D(".88")},{"variance":D(200)}):
        print("Sensitivity",change,round(queue.cost.verify(shallow,winner,**change)[0],12))
    print("Slots, squares, primary and CPU years",slots,squares,round(squares*base[0]/flow.YEAR,6),
          round(host,6))
    fixed = prices[52,56][0]
    assert round(fixed,2) == D("290269.47")
    old_times,_ = frontier.shared_times(queue.CLOCK)
    old = queue.elapsed(old_times,(D(base[0])/flow.SECOND,*base[1:]))[1]
    for reference in (old,fixed):
        print("Reference years, saved years, %, factor",
              round(reference,6),round(reference-years,6),round(100*(1-years/reference),7),
              round(reference/years,8))
    print("Phase ns, primary reduction %, optimal original and selected years, saved %")
    for ns,pct in [(D(t),0) for t in (".8","1.8","2")]+[(queue.CLOCK,p) for p in (1,5,10)]:
        scenario = charges(inputs,pct)
        reference = quote(queue.FROZEN,ns,scenario)[0]
        change = quote(winner,ns,scenario)[0]
        print(ns,pct,round(reference,5),round(change,5),round(100*(1-change/reference),6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--census",action="store_true",help="regenerate the eight physical count pairs")
    parser.add_argument("--physical",action="store_true",help="time the two frozen CPU schedules")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 60
        main(args.census,args.physical)
