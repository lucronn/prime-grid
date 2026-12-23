"""Extend the verified 62-bit scan of the first Phi10 candidate up to 2^64."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import validate
import trial
import check64
from trial import STRIDE, hashes, require
from assemble import changed


def read(name):
    return json.loads((HERE / name).read_bytes())


def leader():
    previous = validate.evaluate()
    row = next(trial.inputs())
    current = previous["candidates"][0]
    require(previous == validate.load("summary.json") and previous["leader"] == row["rank"] == 0
            and current["rank"] == 0 and current["bits"] == 62 and "factor" not in current,
            "previous coverage changed")
    require(18 <= row["shift"] <= 63 and 0 < row["B"] >> 18 < 1 << 62, "seed overflow")
    return row


def positives():
    cases = list(check64.positives())
    require(8 <= len(cases) <= 256 and len({k for k,_,_ in cases})==len(cases), "control count")
    for k, entry, shift in cases:
        q = STRIDE*k+1
        require(1 << 62 < q < 1 << 64 and 18 <= shift <= 63 and
                0 < entry << (shift-18) < q and validate.hit(entry<<shift,k)==q,
                "wrong control")
    return cases


def bundle():
    source = (HERE.parent / "screen.cu").read_text()
    main = source[:source.index("    void controls()")] + source[source.index("    Group band("):]
    main = main[:main.index("\n}\n\nint main()")] + "\n" + (HERE / "controls.cu").read_text()
    main = changed(main, '"phi10_power.cuh"', '"unsigned.cuh"')
    main = changed(main, "(1ULL<<bits)", "(Big(1)<<bits)")
    main = changed(main, "phi_power(k,", "phi64_power(k,")
    main = changed(main, "phi_minus_one(k)", "phi64_minus_one(k)")
    main = changed(main, "x+q-1", "x ? x-1 : q-1")
    main = changed(main, "hi<=start_at(62) && lo>=start_at(44)",
                   "hi<=start_at(64) && lo>=start_at(62)")
    controls = ["constexpr Control positives[] = {"]
    for row in positives():
        controls.append("    {%dULL,%dULL,%d}," % row)
    table = trial.table().splitlines()
    require(table[2].startswith("    {0, 79200457ULL, 53,"), "wrong base")
    return {"screen.cu": main, "unsigned.cuh": (HERE / "unsigned.cuh").read_text(),
            "common.cuh": trial.common(), "inputs.h": table[1]+"\n"+table[2]+"\n};\n",
            "quartet_tf_power.cuh": (trial.PROJECT / "quartet_tf_power.cuh").read_text(),
            "controls.h": "\n".join(controls+["};",""]), "remote.py": trial.remote()}


def checked():
    row = leader()
    report = check64.verify()
    files = bundle()
    digest = hashes(files)
    require(report["header_sha256"] == digest["unsigned.cuh"], "header changed")
    record = dict(sources=digest, rank=row["rank"], cpu=report)
    path = HERE / "controls.json"
    if not path.exists():
        with path.open("x") as out:
            json.dump(record,out,indent=2)
            out.write("\n")
    require(read("controls.json")==record, "different preflight")
    print(report["cases"],"CPU checks",len(positives()),"positive controls",flush=True)
    return files


def parse(text):
    lines = iter(text.splitlines())
    controls = positives()
    for k,_,_ in controls:
        minus = -(1<<64) % (k*STRIDE+1)
        require(next(lines)==f"positive {k} {minus}", "GPU positive control")
    result = validate.replay("\n".join(lines),leader())
    result["controls"] = len(controls)
    return result


def audit(record):
    result = validate.evaluate(HERE,bundle,parse)
    path = HERE / "summary.json"
    if record:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    require(result==read("summary.json"),"different 64-bit replay")
    print(json.dumps(result, indent=2))


if __name__=="__main__":
    if sys.argv[1:] in (["--audit"],["--record"]):
        audit(sys.argv[1:]==["--record"])
    else:
        trial.launch(HERE,"eff-phi10-u64",2,checked,195)
