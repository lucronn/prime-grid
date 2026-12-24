"""Stage, verify and compile matched T4 carry paths using the current B transform."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from resource import getrusage, RUSAGE_CHILDREN
from time import monotonic

import gfn_fourth_link as link
import gfn_discovery_compact_scale as scale


def span(original):
    """Enclose both public 1,048,576-step multiplier scripts, dropping the leading bit."""
    import gmpy2 as mp
    from gfn_discovery_compact_price import first_exponent, second_exponent

    if original.d == 484:
        factor, length, prefix = 11**11, 332_504_891, first_exponent(original)
    else:
        assert original.d == 538
        factor, length, prefix = 269**5, 332_716_830, second_exponent()
    width = (1 << 20)+1
    divisor = 2*original.s**2*factor
    edges = []
    for mode in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=width+192, round=mode):
            power = mp.mpfr(original.radix)**(1<<21)/divisor
            mantissa, shift = power.as_mantissa_exp()
            assert mantissa.bit_length()+shift == length
            edges.append((mantissa >> (mantissa.bit_length()-width)).digits(2))
    lower, upper = edges
    assert lower == upper and lower.startswith(prefix) and len(lower) == width
    return lower[1:]


def panel(root, write=False, record=False, baseline=None, *,
          arms=None, generate=None, record_arm="packed"):
    from gfn_discovery_compact_lift import ARMS, implementation, parity
    from gfn_discovery_compact_price import fixture

    if arms is None:
        arms = ARMS
    if generate is None:
        generate = implementation
    assert not record or record_arm in arms
    base = link.linked(None,False)
    carry, plan = parity.kernel.CARRY, parity.kernel.PLAN
    fields = parity.rounded.ARITHMETIC
    allowed = {plan, fields}
    published = parity.sources(fixture(484))
    assert all(base[name] == published[name] for name in allowed | {carry})
    if baseline:
        assert all((baseline/key).read_bytes() == text.encode() for key,text in base.items())

    for d in scale.CASES:
        original = fixture(d)
        ordinary = parity.sources(original)
        differences = {key for key in published if published[key] != ordinary[key]}
        assert differences == (allowed if d == 538 else set())
        bits = span(original)
        print(d, "span sha256", sha256(bits.encode()).hexdigest())
        # The shared B transform reads q from each bank, built using the host
        # field list. Ensure there are no other literal variable moduli.
        for key, content in base.items():
            if key not in allowed:
                assert all(str(q) not in content for q,*_ in fixture(484).fields[:5])
        for arm in arms:
            folder = root/str(d)/arm
            trial, header, parameters = generate(original,arm)
            assert [f[0] for f in trial.fields] == [f[0] for f in original.fields]
            data = base | {carry:header, plan:parameters, fields:ordinary[fields]}
            if arm == "base":
                assert all(ordinary[key] == data[key] for key in allowed | {carry})
            if write:
                folder.mkdir(parents=True)
                for key, text in data.items():
                    (folder/key).write_text(text)
            files = {p.name for p in folder.iterdir() if p.suffix in {".cu",".cuh",".h",".inc"}}
            assert files == data.keys()
            digest = sha256()
            for name,text in sorted(data.items()):
                content = (folder/name).read_bytes()
                assert content == text.encode(), (folder,name)
                digest.update(name.encode()+b"\0"+sha256(content).digest())
            print(d, arm, "sources", digest.hexdigest(), flush=True)
            if record and arm == record_arm:
                # The launcher sources are shared byte-for-byte by all six arms.
                link.record(folder,bits)


def build(root, toolkit):
    start = monotonic()
    for d in scale.CASES:
        link.build(root/str(d),toolkit)
    scale.build(root,toolkit)
    usage = getrusage(RUSAGE_CHILDREN)
    print("Total compiler CPU, wall, peak KiB",usage.ru_utime+usage.ru_stime,
          monotonic()-start,usage.ru_maxrss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and build checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("stage","build","verify","record"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--baseline",type=Path)
    parser.add_argument("--toolkit",type=Path,default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    root = args.root.resolve()
    if args.action == "build":
        build(root,args.toolkit.resolve())
    else:
        panel(root,args.action=="stage",args.action=="record",args.baseline)
        if args.action == "stage":
            scale.stage(root)
