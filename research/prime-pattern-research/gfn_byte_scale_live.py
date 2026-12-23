"""Control-flow liveness for the sm_75 PTX emitted by the split-ring probes."""

from dataclasses import dataclass
import re

REGISTERS = re.compile(r"%(?:rd|rs|r|p)\d+")
MMA = "mma.sync.aligned.m8n8k16.row.col.s32.s8.s8.s32"
MATRIX = "ldmatrix.sync.aligned.m8n8.x4.shared.b16"


@dataclass
class Instruction:
    op: str
    text: str
    write: int
    read: int
    following: tuple


def decode(body):
    names = {}
    labels = {}
    program = []

    def mask(operands):
        result = 0
        for reg in REGISTERS.findall(operands):
            result |= 1 << names.setdefault(reg, len(names))
        return result

    for line in body.splitlines():
        text = line.partition("//")[0].strip()
        if not text or text.startswith("."):
            continue
        if text.endswith(":"):
            labels[text[:-1]] = len(program)
            continue
        assert text.endswith(";"), text
        parts = text[:-1].split(None, 1)
        pred = 0
        if parts[0].startswith("@"):
            pred = mask(parts[0])
            parts = parts[1].split(None, 1)
        op = parts[0]
        args = parts[1] if len(parts)>1 else ""
        following = (len(program)+1,)
        write, read = 0, pred
        if op.startswith("bra"):
            following = (args, *following) if pred else (args,)
        elif op == "ret":
            following = ()
        elif op.startswith(("bar.", "barrier.", "st.")):
            read |= mask(args)
        else:
            assert not pred, text
            # mov, ldmatrix, mma and vector loads may have multiple outputs.
            delim = "}" if args.startswith("{") else ","
            destination, _, sources = args.partition(delim)
            write = mask(destination)
            read = mask(sources)
            assert write, text
        program.append(Instruction(op, text, write, read, following))
    for ins in program:
        ins.following = tuple(labels.get(v, v) for v in ins.following)
    return program, names


def solve(program):
    # One bit per register. The finite, monotone recurrence starts at empty.
    live = [0]*len(program)
    change = True
    while change:
        change = False
        for i in reversed(range(len(program))):
            ins = program[i]
            future = 0
            for j in ins.following:
                future |= live[j]
            before = ins.read | (future & ~ins.write)
            if live[i] != before:
                assert live[i] & ~before == 0
                live[i] = before
                change = True
    assert live[0] == 0
    return live


def reached(program, start, stop):
    seen = set()
    pending = [start]
    while pending:
        i = pending.pop()
        if i not in seen and i not in stop:
            seen.add(i)
            pending.extend(program[i].following)
    return seen


def controls():
    block = """
    mov.b32 %r1, 7;
    mov.b32 %r2, 1;
    mov.b64 %rd1, 0;
    again:
    add.s32 %r3, %r1, %r2;
    st.global.b32 [%rd1], %r3;
    setp.gt.u32 %p1, %r3, 10;
    @%p1 bra again;
    ret;
    """
    program, names = decode(block)
    live = solve(program)
    active = [{name for name, bit in names.items() if bits >> bit & 1} for bits in live]
    assert active[3] == {"%r1", "%r2", "%rd1"}
    assert active[4] == active[3] | {"%r3"}
    assert active[6] == active[3] | {"%p1"}
    assert not active[-1]
    short, _ = decode(block.replace("@%p1 bra again;", ""))
    assert solve(short)[4].bit_count() == 2


def profile(body, ops, pinned):
    program, names = decode(body)
    assert len(program) == sum(ops.values())
    live = solve(program)
    general = sum(1 << bit for reg, bit in names.items() if not reg.startswith("%p"))
    double = sum(1 << bit for reg, bit in names.items() if reg.startswith("%rd"))

    def words(bits):
        return (bits & general).bit_count() + (bits & double).bit_count()

    grid, = [i for i, ins in enumerate(program) if ins.op == "bar.sync"]
    fork = grid+1
    assert program[fork].op == "bra"
    columns, carry = program[fork].following
    # The carry arm falls through. The taken branch enters the column arm.
    stop = {grid, fork}
    left = reached(program, columns, stop)
    right = reached(program, carry, stop)
    assert any(program[i].op.startswith("shfl.") for i in left-right)
    assert not any(program[i].op.startswith("shfl.") for i in right-left)
    assert sum(program[i].op == MMA for i in right-left) == (108 if pinned is not None else 0)
    # The first counted publication on every bootstrap path enters advance().
    barriers = [i for i in right-left if program[i].op == "barrier.sync"]
    first, = [i for i in barriers if set(barriers) <= reached(program, i, stop)]
    steady = reached(program, first+1, stop)-left
    assert sum(program[i].op == MMA for i in steady) == (72 if pinned is not None else 0)
    assert sum(program[i].op == "st.global.b32" for i in steady) == (11 if pinned is None else 0)

    b_words = 0
    for ins in program:
        if ins.op == MMA:
            reg = REGISTERS.findall(ins.text)[3]
            b_words |= 1 << names[reg]
    if pinned is not None:
        assert b_words.bit_count() == 18
        assert (live[grid] & b_words).bit_count() == pinned
        assert sum(program[i].op == "ld.shared.b32" for i in right-left) == 6+18-pinned
        coeffs = set()
        for i in steady:
            if program[i].op == "dp2a.hi.s32.s32":
                coeffs.add(REGISTERS.findall(program[i].text)[1])
        assert len(coeffs) == 11
        moves = {REGISTERS.findall(program[i].text)[0] for i in steady
                 if program[i].op == "mov.b32" and program[i].read == 0}
        assert coeffs <= moves
        for op, count in ((MATRIX, 3), ("dp2a.hi.s32.s32", 11), ("ld.shared.v4.b32", 6),
                          ("st.global.v4.b32", 3), ("st.shared.v4.b32", 3), ("bar.warp.sync", 9)):
            assert sum(program[i].op == op for i in steady) == count, op

    # A second diagnostic removes loop-invariant, nonpanel values altogether.
    # It shows the demand of the inner code if addresses can be regenerated.
    written = 0
    for i in left | right:
        written |= program[i].write
    ignore = live[grid] & ~written & ~b_words

    def peak(region, excluded=0):
        return max(words(live[i] & ~excluded) for i in region)

    col = left-right
    startup = right-left-steady
    # Exclude the fresh dummy values defined *after* the last column store.
    during = {words(live[i] & b_words) for i in col if program[i].op.startswith("st.")}
    assert during == {words(live[columns] & b_words)}
    return (len(program), len(steady), words(live[grid]), peak(col), peak(steady),
            peak(startup), peak(col, ignore), peak(steady, ignore), during.pop())
