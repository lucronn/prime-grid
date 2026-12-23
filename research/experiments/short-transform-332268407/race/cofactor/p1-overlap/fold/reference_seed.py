"""Verify the new target's first two modular reductions independently."""
import json
import math
from pathlib import Path
import sys
from public.check import record

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import seed


def generate():
    entry = record()
    return seed.evaluate(entry["p"],entry["word"],math.lcm(*range(1,seed.B1+1)))


if __name__=="__main__":
    seed.require(sys.argv[1:] in ([],["--record"]),"usage: reference_seed.py [--record]")
    path = HERE/"reference_seed.json"
    result = generate()
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    seed.require(seed.read(path)==result, "reference drift")
    print(result["p"], result["exponent_bits"], [r["low64"] for r in result["checks"]])
