"""Sector replay for paired column blocks with two scratch slots."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


ROOT = Path(__file__).resolve().parent
DRIVER = r"""
int main() {
    check_cache();
    const Layout layout{Plan::records};
    const char* labels[] = {"fully","physical","low","fold","mix"};
    for (auto order : {Order::phase,Order::striped}) {
        for (int half : {8,7,6}) {
            for (int slots : {3,2}) {
                record_slots = slots;
                for (auto index : {Index::fully,Index::low,Index::fold,Index::mix}) {
                    if (half==7 && index!=Index::fully) continue;
                    const auto counts = Boundary{layout,Cache(half*mib/2,index)}.run(order);
                    assert(counts.requests == 6*image+4*mib+rows*(fields+1));
                    std::printf("%s %d %s %d %d %d\n",labels[int(index)],slots,
                                order_name[int(order)],512*half,counts.fills,counts.drains);
                }
            }
        }
    }
}
"""


def program(original):
    # Keep the existing access orders, set maps and writeback accounting.
    # The original lifetime test assumes distinct blocks for both directions.
    # The paired-block lifetime check lives in gfn_ring_duplex.py.
    code = (ROOT/"gfn_warp_ring.cpp").read_text().split("int main(")[0]
    if original:
        return code+DRIVER.replace("{3,2}", "{3}").replace("record_slots = slots;", "")
    code = _replace(code, "struct Layout {", "int record_slots = 3;\nstruct Layout {")
    code = _replace(code, "return base+sectors*(tile%3);",
                    "return base+sectors*(tile%record_slots);")
    code = _replace(code, "constexpr int draws = image+3*sectors*group_size;",
                    "const int draws = image+record_slots*sectors*group_size;")
    code = _replace(code, "assert(slot < 3);", "assert(slot < record_slots);")
    return code+DRIVER


def replay():
    results = {}
    baseline = {}
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"cache"
        for original in (True, False):
            run(["clang++", "-std=c++17", "-O3", "-x", "c++", "-", "-o", binary],
                text=True, input=program(original), check=True, timeout=25)
            output = run([binary], capture_output=True, text=True, check=True, timeout=60)
            for line in output.stdout.splitlines():
                index, slots, order, capacity, fills, drains = line.split()
                key = index, order, int(capacity)
                counts = int(fills), int(drains)
                if original:
                    baseline[key] = counts
                    continue
                if slots == "3":
                    assert baseline[key] == counts
                results.setdefault(key, {})[int(slots)] = 176+sum(counts)/32768
    assert len(baseline) == 18
    return results


def evaluate(results):
    assert len(results) == 18
    reference = {
        ("fully",4096): (360.141,445.391), ("fully",3584): (360.141,445.391),
        ("fully",3072): (445.391,445.391), ("low",4096): (369.104,369.737),
        ("low",3072): (369.414,370.406), ("fold",4096): (377.648,413.983),
        ("fold",3072): (585.095,463.132), ("mix",4096): (365.134,405.985),
        ("mix",3072): (486.892,445.899),
    }
    inverse, forward, carry, middle = 1022, 1039, 770, 2382
    work = 11*(1<<17)*(inverse+forward+middle)+8257*256*carry
    original = 127*2*inverse+2*(forward+carry)+forward
    paired = (2*inverse+max(inverse,2*carry)+125*(inverse+forward)
              +2*max(forward,2*carry)+forward)
    assert (work, original, paired) == (8033501696, 264245, 265328)
    target = 43.36
    extra = 4999.562*40*512*(paired-original)/work
    promising = 0
    print("Critical-load change in us, original and paired work", extra, original, paired)
    print("Set mapping, KiB, order, original and paired MiB, equivalent us, fraction needed")
    for (index, capacity), old in reference.items():
        for order, prior in zip(("phase", "striped"), old, strict=True):
            values = results[index, order, capacity]
            assert abs(values[3]-prior) < .000501
            saved = (values[3]-values[2])*(1<<20)/320000
            promising += saved > target+extra
            if index == "fully":
                if capacity >= 3584 or order == "phase":
                    assert values[2] == 358.765625
                if order == "striped":
                    assert saved > target+extra
            print(index, capacity, order, round(values[3], 6), round(values[2], 6), round(saved, 6),
                  round((target+extra)/saved, 6) if saved > 0 else "none")
    print("Scenarios clearing the observed threshold at full conversion", promising)
    striped = results["fully", "striped", 4096]
    equivalent = D(striped[3]-striped[2])*(1<<20)/320000
    return equivalent, D(40*512*(paired-original))/work


def adjusted(run, saving, arm):
    """Inject a hypothetical microsecond change only at the internal boundaries."""
    rows = []
    for row in run.result.slices:
        rates = list(row.rates)
        rates[arm] -= saving*(row.count-1)/(1000*row.count)
        rows.append(replace(row, rates=tuple(rates)))
    return replace(run, result=replace(run.result, slices=rows))


def price_sensitivity(equivalent, load_fraction):
    from flint import ctx
    from gfn_ring_materialization import ARCHIVE, SLICES, V, exposure, prices, sustained

    with redirect_stdout(None), ctx.workprec(192):
        prior = sustained.previous()
        runs = [sustained.parser.replay(point, key) for point, (key, _) in ARCHIVE.items()]
        assert all(sustained.evaluate(run) for run in runs)
        plans = exposure.study()
    rates, draw, export = prices(runs, prior)
    penalty = D("4999.562")*load_fraction
    charged_penalty = 1000*load_fraction*sum(ms*q for ms, q in zip(rates[V], SLICES, strict=True))/sum(SLICES)

    def device_rates(net):
        changed = [adjusted(run, net, V) for run in runs]
        return prices(changed, prior)[0][V]

    def charged_rates(net):
        return [ms-net*(q-1)/(1000*q) for ms, q in zip(rates[V], SLICES, strict=True)]

    print("Bandwidth equivalent, device and charged load penalties in us",
          *(round(v, 6) for v in (equivalent, penalty, charged_penalty)))
    for case, extra in plans:
        earlier = case.price(exposure.cyclic.MIXED, exposure.cyclic.PLAIN).total+extra
        matched = case.price(*prior[0], prior[1], prior[2]).total+extra
        current = case.price(*rates[V], draw, export).total+extra
        print("Density, earlier, matched, current", case.density, *(round(v, 6) for v in
              (earlier, matched, current)))
        for label, transfer, cost in (("slice", device_rates, penalty),
                                      ("charged", charged_rates, penalty),
                                      ("stress", charged_rates, charged_penalty)):
            def total(net):
                return case.price(*transfer(net), draw, export).total+extra

            lo, hi = D(0), D(100)
            assert total(lo) == current > earlier > total(hi)
            while hi-lo > D("1e-8"):
                mid = (lo+hi)/2
                if total(mid) > earlier:
                    lo = mid
                else:
                    hi = mid
            projected = total(equivalent/4-cost)
            print(label, "net us needed, conversion %, years at 25%, saved vs earlier and matched",
                  *(round(v, 6) for v in (hi, 100*(hi+cost)/equivalent, projected,
                                         earlier-projected, matched-projected)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 60
        price_sensitivity(*evaluate(replay()))
