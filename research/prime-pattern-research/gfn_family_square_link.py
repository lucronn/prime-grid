"""Build the two public 116-cut square endpoints through the measured B launch path."""

from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gmpy2 as mp

from gfn_discovery_parity_price import small_powers
from gfn_family_spacing_launch import exponent, plan
from gfn_family_square_arithmetic import N, cases, emit, fields, first, parts, specialize
from gfn_family_square_schedule import inventory, selection
from gfn_family_square_wave import sources
from gfn_five_sources import _replace
from gfn_fourth_link import UNIT, linked, panels, port_data, record
from gfn_fourth_port import dense, rounded
from gfn_fourth_split import MIDDLE, TERMINAL, function


SPAN = 1 << 20
GUARD = "#if !defined(COLUMN_KERNELS)"
HOST = "#if defined(__CUDACC__) || defined(__CUDA__)"


@cache
def endpoints(mask):
    rows, columns, kept, _ = selection(mask, 116)
    live = inventory(mask)[2]
    allowed = sum(1 << j for j in kept)
    limits = [(row.key*columns[j], i, j)
              for i, (row, bits) in enumerate(zip(rows, live, strict=True))
              if (s := bits & allowed) for j in (first(s), s.bit_length()-1)]
    ends = min(limits), max(limits)
    assert [(i, j) for _, i, j in ends] == [(2484, 961), (1313, 2877)]
    assert [parts(radix)[0] for radix, _, _ in ends] == [2, 3]
    return {name: emit.plan(radix, fields(rows[i]))
            for name, (radix, i, j) in zip(("low", "high"), ends, strict=True)}


def script(p):
    """Obtain the first span of C^N / (2W) by two outward-rounded methods."""
    _, odd = parts(p.radix)
    a, b = (q for q, *_ in p.fields[3:5])
    assert odd % (a*b) == 0
    w = (a*b)**2*prod(small_powers(odd//(a*b)))
    assert pow(p.radix, 16, w) == 0
    bits = SPAN+1
    keep = bits+(2*w).bit_length()+160
    lo = hi = mp.mpz(p.radix)
    offset = 0
    assert N == 1 << 21
    for _ in range(21):
        trim = max(0, 2*hi.bit_length()-keep)
        lo = lo*lo >> trim
        hi = -(-hi*hi >> trim)
        offset = 2*offset+trim
    lo, hi = lo//(2*w), -(-hi//(2*w))
    drop = lo.bit_length()-bits
    assert drop > 0 and lo >> drop == hi >> drop
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=bits+160, round=direction):
            value = mp.mpfr(p.radix)**N/(2*w)
            mantissa, shift = value.as_mantissa_exp()
            assert mantissa.bit_length()+shift == lo.bit_length()+offset
            assert mantissa >> (mantissa.bit_length()-bits) == lo >> drop
    suffix = (lo >> drop).digits(2)[1:]
    assert len(suffix) == SPAN
    return suffix


def index_dispatch(data, p):
    """Use the launch coordinate for the uniform decision, keeping the bank layout."""
    result = data.copy()
    header = data[rounded.LAYOUT]
    primes = tuple(q for q, *_ in p.fields)
    rule = "("+" || ".join(f"q=={q}" for q in primes[:3])+")"
    assert header.count(rule) == 3
    old = function(header, TERMINAL)
    arm = _replace(old, TERMINAL, TERMINAL.replace("int start)", "int start, bool rotated)"))
    arm = _replace(arm, "if ("+rule+")", "if (rotated)")
    # Host callers pass a field prime instead of a grid coordinate.
    host = TERMINAL+"\n    terminal(x,q,table,start,"+rule+");\n}"
    header = _replace(header, old, arm+"\n\n"+host)
    body = function(header, MIDDLE)
    assert body.count("const int field = blockIdx.y;") == 1
    assert "const Bank* table = roots+field;" in body
    ordered = " &&\n                  ".join(f"primes[{i}]=={q}u" for i, q in enumerate(primes))
    call = f"""    static_assert(fields==11 && {ordered});
    terminal(x,q,table,start,field<3);"""
    result[rounded.LAYOUT] = _replace(header, body, _replace(body, "    terminal(x,q,table,start);", call))
    return result


def screen():
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        sources(folder)
        result = {name: (folder/name).read_text()
                  for name in ("gfn_inverse_gate.cuh", "gfn_progression.cuh")}
        result[UNIT] = (folder/"device.cu").read_text()
    return result


def builds(mask):
    yield "base", linked(None, False)
    template = linked(panels()["public"], False)
    for name, p in endpoints(mask).items():
        payload = specialize(template, p)
        print(name, "radix and fields", p.radix, tuple(q for q, *_ in p.fields))
        yield name, payload
        yield name+"_index", index_dispatch(payload, p)
    yield "screen", screen()


def stage(root, mask, write=False):
    for name, payload in builds(mask):
        folder = root/name
        if write:
            folder.mkdir(parents=True)
        digest = sha256()
        for file, content in sorted(payload.items()):
            if write:
                (folder/file).write_text(content)
            assert (folder/file).read_text() == content, file
            digest.update(file.encode()+b"\0"+sha256(content.encode()).digest())
        print(name, "source digest", digest.hexdigest())


def launch(root, mask):
    replay = exponent(plan().radix).digits(2)[1:]
    record(root/"base", replay)
    for name, p in endpoints(mask).items():
        bits = script(p)
        print(name, "public mixed script", sha256(bits.encode()).hexdigest())
        for suffix in ("", "_index"):
            record(root/(name+suffix), bits)


def verify(root, mask):
    # Restore only the two preprocessor guards that hide CUDA intrinsics
    # from the host. Verify that all arithmetic sent to the guest matches.
    template = port_data(panels()["public"], False)
    for name, p in endpoints(mask).items():
        baseline = specialize(template, p)
        indexed = index_dispatch(baseline, p)
        for suffix, data in (("", baseline), ("_index", indexed)):
            folder = root/(name+suffix)
            header = (folder/rounded.LAYOUT).read_text()
            assert header.count(GUARD) == 2 and header.replace(GUARD, HOST) == data[rounded.LAYOUT]
            assert (folder/rounded.ARITHMETIC).read_text() == data[rounded.ARITHMETIC]
        # The indexed kernel's CPU overload passes exactly the q-based decision.
        # Only the CUDA entry point replaces that decision with field < 3.
        with TemporaryDirectory() as work:
            dense(Path(work), p.radix, indexed, field_cases=cases((p.radix,), plan=p),
                  rotated_test="(q==primes[0] || q==primes[1] || q==primes[2])")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    cli = ArgumentParser()
    cli.add_argument("action", choices=("stage", "record", "dense"))
    cli.add_argument("root", type=Path)
    cli.add_argument("mask", type=Path)
    args = cli.parse_args()
    root = args.root.resolve()
    stage(root, args.mask, write=args.action == "stage")
    if args.action == "record":
        launch(root, args.mask)
    if args.action == "dense":
        verify(root, args.mask)
