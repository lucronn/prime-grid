"""Compare fused signed multiply-adds with shared pairs in the scaled GFN step."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_middle_scout as middle
import gfn_skip_weave as weave
from gfn_five_sources import _replace
from gfn_skip_signal import front, moved


PILOTS = ("adjust", "linear", "fused", "mask")
TRIALS = ("signed", "joined", "fold", "address")
FINALS = ("constant", "runtime", "finish")
SELECTED = "constant"
PIN = "827d987f2738b7f30d7d00c638d28374ac800a1e250b12ed67742493a7d6c3b1"
CARRY = "gfn_dither_carry.cuh"


def fused_reduction(source):
    """The correction product has the numerator's exact low word, including on faults."""
    source = _replace(source, "DITHER_STEP S reduce(W bits, S q) {",
                      "template<bool Paired>\nDITHER_STEP S reduce(W bits, S q) {")
    line = "    const S low = S(U(bits)*(2u-U(q)));"
    source = _replace(source, line, line+"""
    if constexpr (!Paired) {
        const W adjusted = bits+W(I(low)*(-q));
        return S(adjusted>>32);
    }""")
    assert source.count(" = reduce(") == 3
    return source.replace(" = reduce(", " = reduce<Paired>(")


def sign_mask(source):
    """Form -(int64_t)p as (int32_t)~p + 1 in the wrap lane, even for INT_MIN."""
    return _replace(source, "        const I incoming = index ? I(previous.p[j]) : -I(previous.p[j]);",
                    """        const U wrap = U(index == 0);
        const I incoming = Paired ? (index ? I(previous.p[j]) : -I(previous.p[j]))
                                  : I(S(U(previous.p[j])^(0u-wrap)))+wrap;""")


def signed_mac(source, merge):
    helper = """// The low and high halves form one accumulator with modulo-2^64 wrap.
DITHER_STEP W accumulate(S x, S factor, W total) {
#if defined(__CUDA_ARCH__)
    W result;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(result) : "r"(x), "r"(factor), "l"(total));
    return result;
#else
    return W(I(x)*factor)+total;
#endif
}

"""
    marker = "DITHER_STEP S reduce(W bits, S q) {"
    source = _replace(source, marker, helper+marker)
    source = _replace(source, "body += W(I(h)*row.current)+W(I(incoming)*row.previous);",
                      "body = accumulate(h,row.current,body);\n"
                      "            body = accumulate(incoming,row.previous,body);")
    if merge:
        source = fused_reduction(source)
        source = _replace(source, "bits+W(I(low)*(-q))", "accumulate(low,-q,bits)")
    return sign_mask(source)


def install(data, arm):
    assert arm in (*PILOTS, *TRIALS, *FINALS)
    carry, layout, ring = CARRY, front.LAYOUT, front.RING
    code = data[carry]
    if arm == "adjust":
        code = _replace(code, "        if constexpr (Paired) {\n            const S first = S(U(h)",
                        "        if constexpr (Paired && !Weighted) {\n            const S first = S(U(h)")
    else:
        assert data[ring].count("<true,A") == 5
        data[ring] = data[ring].replace("<true,A", "<false,A")
    if arm in ("fused", "mask"):
        code = fused_reduction(code)
    if arm == "mask":
        code = sign_mask(code)
    if arm in (*TRIALS, *FINALS):
        code = signed_mac(code, arm in ("joined", "fold", "address"))
    data[carry] = code
    if arm in FINALS:
        mode = {"constant": "wide", "runtime": "both", "finish": "fused"}[arm]
        data[layout] = middle.transform(data[layout], mode, unsigned=True, runtime=arm == "runtime")
    elif arm != "address":
        mode = "wide" if arm == "fold" else "both"
        data[layout] = middle.transform(data[layout], mode, unsigned=arm in TRIALS)
    if arm in (*TRIALS, *FINALS):
        data[layout] = middle.addresses(data[layout])


def sources(arm, point):
    data = weave.sources("inverse", point)
    install(data, arm)
    return data


def native_signature(root):
    """Bind generated source and both cubins, counting the updated middle on exit."""
    from gfn_skip_counts import verified
    from gfn_skip_direct_counts import audit
    from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
    from gfn_skip_scale_sass import EXIT, exits

    pin = sha256()
    for point in moved.POINTS:
        folder = root/f"{SELECTED}_{point}"
        data = sources(SELECTED, point)
        assert all((folder/key).read_bytes() == value.encode() for key, value in data.items())
        assert (folder/"exit.cu").read_text() == EXIT
        pin.update(moved.fingerprint(data).encode())
        for name in ("square.cubin", "exit.cubin"):
            pin.update(sha256((folder/name).read_bytes()).digest())
        step, triple = audit(folder, True)
        assert step == triple and sum(step.visits) == 143_396_040
        boundary = step.visits[-1]
        for name, code in verified(folder).items():
            if "7columns" in name:
                occupancy(folder, name)
                phase = "inverse" if "ILb1E" in name else "forward"
                boundary += PER_FIELD*sum(n*len(trace(code, phase, True, key == "S"))
                                         for key, n in GROUPS.items())
        last = exits(folder, True)
        assert last[1] == last[3] and boundary+last[1] == 155_040_453
        print(point, "exit", boundary+last[1])
    return pin.hexdigest()


def check_files(root):
    assert native_signature(root) == PIN
    print("Matched direct sources and native code", PIN)


def pilot(root, arms, point="one"):
    for arm in arms:
        folder = root/f"{arm}_{point}"
        folder.mkdir(parents=True)
        data = sources(arm, point)
        moved.stage(folder, data)
        print(folder.name, moved.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    cli = ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--pilot", type=Path)
    group.add_argument("--trial", type=Path)
    group.add_argument("--finals", type=Path)
    group.add_argument("--stage", type=Path)
    group.add_argument("--check", type=Path)
    group.add_argument("--join", action="store_true")
    args = cli.parse_args()
    if args.pilot:
        pilot(args.pilot, PILOTS)
    elif args.trial:
        pilot(args.trial, TRIALS)
    elif args.finals:
        pilot(args.finals, FINALS)
    elif args.stage:
        for point in moved.POINTS:
            pilot(args.stage, (SELECTED,), point)
    elif args.check:
        check_files(args.check)
    else:
        from gfn_skip_signal_join import check

        for point in moved.POINTS:
            with TemporaryDirectory() as tmp:
                check(Path(tmp), SELECTED, point, data=sources(SELECTED, point), paired_reference=True)
