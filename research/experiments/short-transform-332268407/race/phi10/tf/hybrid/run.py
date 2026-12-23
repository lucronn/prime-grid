"""Compare compressed columns with six different middle kernels on the T4."""
from pathlib import Path
import json
from math import isfinite
from statistics import mean, median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import validate
import trial
from assemble import PLAN, changed, checked, hashes, require

NAMES = ["compressed2", "full2", "compressed3", "full3", "compressed4", "full4"]
ORDER = [0, 1, 5, 2, 4, 3]


def load(path):
    return json.loads((HERE/path).read_bytes())


def bundle():
    files = checked()
    driver = files["bench.cu"]
    prefix = driver[:driver.index("    double measure(W bits)")] + "};\n\n"
    prefix = changed(prefix, "template<class Field>\n__global__ void __launch_bounds__(256,2)",
                     "template<class Field, int Occupancy=2>\n"
                     "__global__ void __launch_bounds__(256,Occupancy)")
    files["bench.cu"] = (prefix + (HERE / "race.cu").read_text() + "\n" +
                          driver[driver.index("int main() try"):])
    return files


def prepare():
    files = bundle()
    reference = load("../../cuda/summary.json")
    require(reference["rank"] == PLAN["rank"] == 0 and reference["prefix_end"] == 413,
            "different arithmetic reference")
    expected = {(i,j) for i in range(6) for j in range(6) if i!=j}
    observed = {((i+r)%6, (j+r)%6) for r in range(6) for i,j in zip(ORDER,ORDER[1:])}
    require(expected == observed, "unbalanced timing order")
    for name, source in checked().items():
        if name != "bench.cu":
            require(files[name] == source, "changed arithmetic or controller")
    record = dict(sources=hashes(files), prior_states=reference["states"], order=ORDER)
    path = HERE/"controls.json"
    if not path.exists():
        with path.open("x") as stream:
            json.dump(record,stream,indent=2)
            stream.write("\n")
    require(record==load("controls.json"), "changed inputs")
    print(len(observed),"ordered pairs",len(trial.controller.encode(files)),"encoded bytes",flush=True)
    return files


def parse(text):
    reference = load("../../cuda/summary.json")["states"]
    require(reference == load("controls.json")["prior_states"], "changed control states")
    states = {}
    lines = iter(text.splitlines())

    def agree(i):
        label,index,*values = next(lines).split()
        words = list(map(int,values))
        require(label=="agree" and int(index)==i and len(words)==3, "missing comparison")
        if str(i) in reference:
            require(reference[str(i)]==words, "reference differs")
        states[str(i)] = words

    def samples(first):
        results = []
        for r in range(6):
            start = first+64*r
            times = [None]*6
            for label in ORDER:
                tag, step, mode, value = next(lines).split()
                time = float(value)
                require(tag=="time" and int(step)==start and int(mode)==(label+r)%6 and
                        0<time<100 and isfinite(time), "bad sample")
                times[int(mode)] = time
            agree(start+64)
            results.append(times)
        return results

    agree(26)
    agree(27)
    agree(28)
    require(next(lines)=="done prefix","GMP prefix failed")
    mixed = samples(28)
    agree(413)
    require(next(lines)=="done dense","GMP check failed")
    plain = samples(413)
    require(list(lines)==["done suffix","PASS"],"unfinished timing")
    require(len(states)==len(set(map(tuple,states.values())))==16,"repeated state")
    weights = PLAN["mixed_prefix"], PLAN["plain_suffix"]
    total = sum(weights)
    require(total==PLAN["main_squares"]==332352450,"different proof exponent")
    modes = {}
    for i, name in enumerate(NAMES):
        x = [row[i] for row in mixed]
        y = [row[i] for row in plain]
        weighted = (mean(x)*weights[0]+mean(y)*weights[1])/total
        modes[name] = dict(mixed_ms=mean(x), plain_ms=mean(y), weighted_ms=weighted,
                           median_ms=(median(x)*weights[0]+median(y)*weights[1])/total,
                           arithmetic_days=weighted*total/86400000,
                           faster_blocks=sum(row[i]<row[0] for row in mixed+plain))
    fastest = min(NAMES,key=lambda n:modes[n]["weighted_ms"])
    return dict(rank=PLAN["rank"], fastest=fastest, modes=modes, states=states,
                mixed=mixed, plain=plain)


def audit(record):
    result = validate.evaluate(HERE,bundle,parse)
    if record:
        with (HERE/"summary.json").open("x") as stream:
            json.dump(result,stream,indent=2)
            stream.write("\n")
    require(result==load("summary.json"), "timing replay differs")
    print(json.dumps({k:v for k,v in result.items() if k not in ("mixed","plain","states")},indent=2))


if __name__=="__main__":
    if sys.argv[1:] in (["--record"], ["--audit"]):
        audit(sys.argv[1:]==["--record"])
    else:
        trial.launch(HERE,"eff-phi10-middle",3,prepare,210)
