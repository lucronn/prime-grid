"""Trace both uniform branches of the SM75 virtual instruction stream on M4."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_fourth_accumulate import panels, port_data, variants
from gfn_fourth_port import FIXED, FUNNEL, VARIABLE, column, middle_histograms


def counts(body):
    return Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b",body,re.M))


def branches(body,ops):
    assert counts(body)==ops
    assert ops["bra"]==ops["bra.uni"]==1
    assert ops["bar.sync"]==ops["bar.warp.sync"]==2
    test, = re.findall(r"setp\.gt\.s32\s+(%p\d+), %r\d+, "+str(max(VARIABLE))+";",body)
    branch = re.search(r"@"+test+r"\s+bra\s+(\S+);",body)
    assert branch and max(VARIABLE)<min(FIXED)
    after, = re.findall(r"bra\.uni\s+(\S+);",body)
    small = body[branch.end():body.index(branch[1]+":")]
    large = body[body.index(branch[1]+":"):body.index(after+":")]
    assert "bra.uni" in small and "bra" not in large
    return ops-counts(large), ops-counts(small)


def profile(data):
    data = data.copy()
    data["square.cu"] = "#include <cuda_runtime.h>\n"+FUNNEL+data["square.cu"]
    with TemporaryDirectory() as tmp:
        kernels = column.profiles(Path(tmp),data)
    assert len(kernels)==7
    name, = [n for n in kernels if "middle" in n]
    body, ops = kernels.pop(name)
    return body, ops, {name: op for name,(_,op) in kernels.items()}


def main():
    control = port_data(panels()["public"],False)
    for name,data in variants(control):
        body,ops,rest = profile(data)
        if name=="public":
            small,large = middle_histograms(body,ops,True)
            common = rest
            reference = 5*small.total()+6*large.total()
        else:
            assert rest==common
            small,large = branches(body,ops)
        assert small["mad.wide.s32"]==(102 if name.endswith("_mad") else 0)
        assert large["mad.wide.s32"]==0
        weighted = 5*small.total()+6*large.total()
        print(name,"PTX middle SHA256",sha256(body.encode()).hexdigest())
        for group,arm in zip("ST",(small,large),strict=True):
            print(group,"visits, mad.wide, mul.wide, mul.lo.s64, mad.lo.s64, add.s64, sub.s64",
                  arm.total(), *(arm[op] for op in ("mad.wide.s32","mul.wide.s32","mul.lo.s64",
                                                    "mad.lo.s64","add.s64","sub.s64")))
        print("5S+6T sites, change percent",weighted,round(100*(weighted/reference-1),6))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable the PTX checks")
    main()
