"""Bind the seven screened bases to exact Proth prefixes and compare packed roots."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest.mock import patch

import targets
from targets import PROJECT, ROOT, check
from screen import prefixes

HERE = Path(__file__).resolve().parent
QUARTETS = ROOT.parent
sys.path.insert(0,str(QUARTETS/"next-carry"))
import validate as carry


def read(path):
    return json.loads(path.read_bytes())


def digest(text):
    return sha256(text.encode()).hexdigest()


def replace(text, old, new):
    check(text.count(old)==1, "source changed: "+old[:40])
    return text.replace(old,new)


def header(template, cases):
    rows = []
    schedules = {}
    for c in cases:
        d = c["D"]
        item = prefixes.case(dict(rank="fixed-"+str(c["rank"]),B=c["B"],digits=c["digits"]))
        check(item["d"]==d and item["B"]==d<<53 and item["steps"]==item["mixed"]+item["plain"],
              "wrong exponent")
        if c["rank"]==0:
            check(item==read(ROOT/"schedule.json"), "changed first schedule")
        schedule = {k:item[k] for k in ("first","prefix","d","B","mixed","plain","steps","digits","modulus_bits")}
        schedule["carry"] = carry.analyze(d)
        schedules[str(c["rank"])] = schedule
        blocks = ", ".join("0x"+x+"ULL" for x in item["prefix"])
        rows.append(f"    case {d}u: return {{0x{item['first']}u, {{{blocks}}}}};")
    return replace(template,"    switch (odd) {","    switch (odd) {\n"+"\n".join(rows)), schedules


def lazy(source):
    marker = "template<class Field>\nvoid prepare("
    source = replace(source,marker,(HERE/"compressed.cuh").read_text()+"\n"+marker)
    # Keep the six original measurement orders and the full 31-bit reference.
    source = replace(source,"Engine<Shoup> shoup;","Engine<Shoup,true> shoup;")
    source = replace(source,"Engine<Shoup,true> paired;","Engine<Compressed,true> paired;")
    return replace(source,"Engine<Shoup,true,2> relaxed;","Engine<Compressed,true,2> relaxed;")


def bundle():
    files, cases = targets.build()
    targets.check_masks(cases)
    prior = read(QUARTETS/"cuda-next/report.json")["source"]
    check(digest(files["quartet_tf_power.cuh"])==read(QUARTETS/"tf/power-lab/result.json")["source"],
          "unknown trial power")
    for name,expected in prior.items():
        files[name]=(PROJECT/name).read_text()
        if name!="colab_quartet.py":
            check(digest(files[name])==expected, "different proof source: "+name)
    files["quartet_schedule.h"], schedules = header(files["quartet_schedule.h"], cases)
    files["quartet_lazy.cuh"] = lazy(files["quartet_lazy.cuh"])
    files["targets.json"] = json.dumps({c["rank"]:c["D"] for c in cases})
    files["remote.py"] = (HERE/"remote.py").read_text()
    return files,cases,schedules


def test_roots(files):
    # Execute the same encoder, decoder, butterfly, and final fold on the host.
    driver=files["quartet_bench.cu"]
    fields=files["quartet_lazy.cuh"]
    source=(HERE/"check.inc").read_text()
    body = driver[driver.index("namespace transform"):driver.index("void check(cudaError_t")]
    body += driver[driver.index("U power("):driver.index("struct Field")]
    body += "}\nnamespace lazy {\nusing namespace transform;\n"
    body += fields[fields.index("constexpr int length"):fields.index("template<int Levels, bool Inverse")]
    source=replace(source,"// FIELD_IMPLEMENTATION",body+"\n}")
    return source


def compile_check(source, libraries=()):
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/"test"
        subprocess.run(["clang++","-std=c++17","-O2","-isystem","/opt/homebrew/include",
                        "-L/opt/homebrew/lib","-x","c++","-",*libraries,"-o",str(binary)],
                       input=source,text=True,check=True,timeout=35)
        return subprocess.check_output([str(binary)],text=True,timeout=12).splitlines()


def controls(files,cases):
    unit = test_roots(files)
    counts = compile_check(unit)
    check(counts==["roots 12582912 cases 50331648"], "incomplete field controls")
    with patch.object(carry, "INPUTS", [c["D"] for c in cases]):
        for name in ("quartet_radix.h","quartet_carry.cuh","quartet_lazy_carry.cuh"):
            check(files[name]==(carry.HERE/name).read_text(),"different carry source")
        code = carry.host_code()
    lines = compile_check(code,("-lgmpxx","-lgmp"))
    check(len(lines)==len(cases)*9,"wrong carry test count")
    for j in range(0,len(lines),3):
        check(lines[j] == ("ref","fold","lazy")[(j//3)%3]+"_"+str(cases[j//9]["D"]),
              "unknown specialization")
        for m,line in zip((1,3),lines[j+1:j+3]):
            check(line.startswith(f"PASS multiplier={m} ") and
                  f"splits={carry.COUNT+2} digits={carry.COUNT} residues={6*carry.COUNT}" in line,
                  "incomplete split or carry")
    return dict(root_test=digest(unit), roots=counts, carry_test=digest(code),
                carry_log=digest("\n".join(lines)), digits=(len(lines)//3)*2*carry.COUNT)


def checked_bundle():
    files,cases,schedules=bundle()
    record=read(HERE/"checked.json")
    check(record["sources"]=={k:digest(v) for k,v in files.items()} and
          record["cases"]==cases and record["schedules"]==schedules,"preflight required")
    return files,cases,schedules


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]),"usage: assemble.py [--record]")
    files,cases,schedules=bundle()
    results=controls(files,cases)
    output=dict(sources={k:digest(v) for k,v in files.items()},cases=cases,schedules=schedules,
                checks=results)
    path=HERE/"checked.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(output,f,indent=2)
            f.write("\n")
    check(output==read(path),"preflight differs")
    print([(c["D"],c["digits"]) for c in cases])
    print(results)
