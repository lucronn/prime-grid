"""Stage the optimized square plan in a temporary PRPLL build and verify the host entry points."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from verify import HERE,CF,B1,B2,ORDERS,read,require

SOURCE = CF.parent/"checked-prpll/src"
TARGET = (B1,B2,210,494,0)


def schedule():
    jobs = [tuple(map(int,line.split())) for line in (HERE/"square.txt").read_text().splitlines()]
    best = read(HERE/"result.json")["best_by_degree"][0]
    raw = "".join(f"{k} {n} " for k,n in jobs).encode()
    require(best["degree"]==2 and best["wheel"]==210 and sha256(raw).hexdigest()==best["schedule_sha256"],
            "wrong square schedule")
    return jobs


def sources():
    jobs = schedule()
    # Assign each prime order to the last selected item containing it. An
    # endpoint need only be a multiple of the order, not the order itself.
    multiples = {v:r for r in ORDERS for v in range(r,210*762+494,r)}
    owner = {}
    for k,n in jobs:
        for a in (210*k-n,210*k+n):
            if a in multiples:
                owner[multiples[a]] = k,n
    counts = Counter(owner.values())
    require(set(owner)==set(ORDERS) and set(counts)==set(jobs) and max(counts.values())==2,
            "incomplete cover")
    cross = sum(counts[k,n]==2 and n>105 for k,n in jobs)
    table = [n for n in range(1,494,2) if n%3 and n%5 and n%7]
    index = {n:i for i,n in enumerate(table)}
    require(len(index)==114 and all(48<=k<=762 and n in index for k,n in jobs),"wrong plan geometry")
    columns = ",".join(str(index[n]) for k,n in jobs)
    lengths = Counter(k for k,n in jobs)
    starts = [0]
    for k in range(48,763):
        starts.append(starts[-1]+lengths[k])
    offsets = ",".join(map(str,starts))
    branch = f"""
  if (plan.B1==10000 && plan.B2==160000 && D==210 && M==494 &&
      out.kLo==48 && out.kHi==763 && nK==715 && plan.nTable()==114) {{
    // For every prime order r in the interval at least one difference
    // satisfies r | (kD-n)(kD+n). Some endpoints are multiples of r.
    static constexpr u32 columns[] = {{{columns}}};
    static constexpr u32 offsets[] = {{{offsets}}};
    out.idx.assign(columns,columns+{len(jobs)});
    out.start.assign(offsets,offsets+716);
    out.nPrimes = {len(owner)};
    out.nPairs = {len(owner)-len(jobs)};
    out.nCross = {cross};
    return;
  }}
"""
    point = "  u64 const nK = out.kHi - out.kLo;"
    cpp = (SOURCE/"Pm1.cpp").read_text()
    header = (SOURCE/"Pm1.h").read_text()
    old = "static constexpr u32 VERSION = 2;"
    require(cpp.count(point)==1 and header.count(old)==1,"unknown PRPLL version")
    # Prevent a checkpoint for the standard schedule from being applied to
    # this ordering, including stages where the k range would otherwise match.
    version = int(sha256(branch.encode()).hexdigest()[:7],16)
    require(version>2,"reserved save version")
    return {"Pm1.cpp":cpp.replace(point,point+branch),
            "Pm1.h":header.replace(old,f"static constexpr u32 VERSION = {version};")}


def execute(folder,cases):
    program = folder/"host"
    subprocess.run(["clang++","-std=c++20","-O1","-Wl,-dead_strip","-I"+str(folder),
                    str(HERE/"host.cpp"),str(folder/"Pm1.cpp"),"-o",str(program)],check=True)
    inputs = "".join(" ".join(map(str,c))+"\n" for c in cases)
    raw = subprocess.check_output([program],input=inputs,text=True)
    lines = iter(raw.splitlines())
    results = []
    for case in cases:
        header = list(map(int,next(lines).split()))
        jobs = [tuple(map(int,next(lines).split())) for _ in range(header[2])]
        results.append((header,jobs))
    require(next(lines,None) is None,"extra plan data")
    return results


def check():
    cases = [TARGET,(15000,15077,30,15,0),(10000,160000,210,494,100),
             (10000,160000,210,492,0),(15000,180000,210,494,0),TARGET]
    files = sources()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)/"src"
        shutil.copytree(SOURCE,folder,ignore=shutil.ignore_patterns("bundle.cpp","*.o"))
        baseline = execute(folder,cases)
        for name,body in files.items():
            (folder/name).write_text(body)
        revised = execute(folder,cases)
    require(baseline[1:-1]==revised[1:-1],"unrelated shape changed")
    require(revised[0]==revised[-1] and revised[0][1]==schedule(),"wrong runtime schedule")
    previous = read(CF/"p1-overlap/fold/result.json")["gpu"]["plan"]
    require(sha256(json.dumps(baseline[0][1],separators=(",",":")).encode()).hexdigest()
            ==previous["schedule_sha256"],"stock replay differs from the measured T4")
    timings = read(HERE/"result.json")["baseline"]
    for plan,name in [(baseline,"previous_products"),(revised,"new_products")]:
        counts = plan[0][0]
        require(counts[0]==len(ORDERS) and counts[1]+counts[2]==len(ORDERS)
                and counts[2]+2*715==timings[name] and counts[3:5]==[114,1],"incorrect counts")
    return dict(stock=baseline[0][0],revised=revised[0][0],controls=[list(c) for c in cases[1:-1]],
                staged_sha256={name:sha256(data.encode()).hexdigest() for name,data in files.items()})


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: adapter.py [--record]")
    result = check()
    path = HERE/"adapter.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    require(result==read(path),"integration replay changed")
    print(result)
