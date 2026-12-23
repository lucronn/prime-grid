"""Stage and inspect matched NVIDIA code for terminal substitutions."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
import re

from gfn_family_dot_offset import FINISH
from gfn_family_four_parent import forced_control, variant
from gfn_five_sources import _replace
from gfn_fourth_accumulate_native import BLOCKS, EXTERIOR, STEPS, WARPS_PER_BLOCK, trace
from gfn_fourth_anchor_link import PUBLIC
from gfn_fourth_link import linked, panels
from gfn_fourth_link_cost import BASE, cases, interval, native, profile
from gfn_fourth_port import rounded
from gfn_fourth_split import TERMINAL, function
from gfn_skip_counts import instructions


def chained(files):
    header = files[rounded.LAYOUT]
    kernel = function(header,TERMINAL)
    assert kernel.count("oriented::finish(") in (2,16)
    result = _replace(header,kernel,FINISH+kernel.replace("oriented::finish(","dot_finish("))
    return {**files,rounded.LAYOUT:result}


def trials(extension=False):
    files = linked(panels()["public"],False)
    yield "public", files
    if extension:
        yield "direct", variant(files,False)
        yield "shared", variant(files)
        yield "public_finish", chained(files)
        yield "shared_finish", chained(variant(files))
        yield "deferred_finish", chained(variant(files,True,False,True))
        return
    yield "public_mad", forced_control(files)
    yield "direct_mad", variant(files,False,True)
    yield "shared_mad", variant(files,True,True)
    yield "deferred", variant(files,True,False,True)
    yield "deferred_mad", variant(files,True,True,True)


def stage(root,write,extension=False):
    names = set()
    for name,data in trials(extension):
        names.add(name)
        folder = root/name
        if name=="public":
            original = data
        else:
            assert [key for key in original if data[key]!=original[key]] == [rounded.LAYOUT]
        if write:
            folder.mkdir(parents=True)
        for filename,body in data.items():
            path = folder/filename
            if write:
                path.write_text(body)
            assert path.read_text()==body, path
    assert {path.name for path in root.iterdir() if path.is_dir()} == names
    return sorted(names-{"public"})


def audit(root, names):
    original, middle_hash = profile(root/"public")
    with redirect_stdout(None):
        code,times,digests,dispatch = native(root/"public")
    name, = [s for s in digests if "middle" in s]
    assert digests.pop(name)==middle_hash and len(digests)==6
    assert middle_hash=="64c73dd1c23d36954f4c05277a0f47797048b36aa7149a1ca0f69d637d433801"
    before,old_ops = trace(code[name],times[name],"public")
    assert before == (14689,31589,522)
    launches = list(cases())
    assert len(launches)==8 and all(interval(original,n,last)==PUBLIC for _,n,last in launches)
    for arm in names:
        folder = root/arm
        log = (folder/"compiler.txt").read_text()
        entry, = [e for e in log.split("Compiling entry function '") if e.startswith(name+"' for 'sm_75'")]
        spills = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads",entry)
        if any(map(int,spills.groups())):
            report = (folder/"resource.txt").read_text()
            assert f"Function {name}:" in report
            record = report.split(f"Function {name}:")[1].strip().splitlines()[0]
            assert f"STACK:{spills[1]} SHARED:17408 LOCAL:0" in record
            first = instructions((folder/"assembly.txt").read_text(),False,kernel_count=7)
            assert first == instructions((folder/"second.txt").read_text(),True,kernel_count=7)
            for mnemonic in ("STL","LDL"):
                assert any(s.startswith(mnemonic) for s in first[name])
            print(arm,"rejected frame/store/load bytes",spills.groups())
            continue
        code,times,image,table = native(folder)
        changed = image.pop(name)
        assert image==digests and table==dispatch and changed!=middle_hash
        weighted,ops = trace(code[name],times[name],arm)
        measured = tuple(w*BLOCKS*WARPS_PER_BLOCK for w in weighted)
        plan = dict(original,middle=measured)
        trial, = {interval(plan,n,last) for _,n,last in launches}
        assert trial == tuple(a+STEPS*b for a,b in zip(EXTERIOR,measured,strict=True))
        print("Weighted op counts added and removed",ops-old_ops,old_ops-ops)
        print(arm,"digest and middle totals",changed,measured)
        print(arm,"interval",trial)
        for label,reference in (("public",PUBLIC),("B",BASE)):
            print("Change versus",label,[f"{v/r-1:+.8%}" for v,r in zip(trial,reference,strict=True)])
        print("Improved visits and spacing",all(trial[k]<PUBLIC[k] for k in (0,1)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Keep the binary checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("stage","audit"))
    parser.add_argument("directory",type=Path)
    parser.add_argument("--extension", action="store_true")
    args = parser.parse_args()
    names = stage(args.directory,args.mode=="stage",args.extension)
    if args.mode=="audit":
        audit(args.directory,names)
