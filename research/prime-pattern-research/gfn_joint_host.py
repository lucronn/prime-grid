"""Check independent left/right terminal cuts on the doubled GFN host join."""

from collections import Counter
from ctypes import POINTER, c_uint32, c_uint64
from random import Random
from tempfile import TemporaryDirectory

import gfn_bounded_join as bounded
import gfn_confirm_bound as lookup
from gfn_doubled_order import L, LEFT, RIGHT
from gfn_position_gate import h


ROWS, COLS = len(LEFT), len(RIGHT)
AXES = ROWS+COLS
SEED = 1 << 31


def compact(program, removed_left, removed_right):
    """Move omitted literals to each side's own suffix, preserving the original strides."""
    raw, inputs, seeds, nodes = program
    internal = len(raw)-AXES
    assert internal == 1205 and list(inputs) == LEFT+RIGHT
    indices = []
    for start, group, removed in ((0, LEFT, removed_left), (ROWS, RIGHT, removed_right)):
        keep = [start+i for i, x in enumerate(group) if x not in removed]
        drop = [start+i for i, x in enumerate(group) if x in removed]
        assert len(drop) == len(removed)
        assert all(raw[internal+i] == SEED | inputs[i] for i in drop)
        indices.extend(keep+drop)
    codes = (c_uint32*len(raw))(*raw[:internal], *(raw[internal+i] for i in indices))
    axes = (c_uint32*AXES)(*(inputs[i] for i in indices))
    return codes, axes, seeds-len(removed_left)-len(removed_right), nodes


def run(fn, k, program, *args):
    keys = (c_uint64*(2*AXES))()
    stats = (c_uint64*6)()
    hits = (c_uint32*65)()
    hits[64] = 0xffffffff
    status = fn(k, *program[:2], keys, stats, hits, *args)
    assert hits[64] == 0xffffffff
    values = [keys[i]+(keys[i+1] << 64) for i in range(0, 2*AXES, 2)]
    return status, values, list(stats), sorted(hits[:min(64, stats[5])])


def check(lib, k, program, params, rows, cols):
    _, axes, seeds, nodes = program
    status, keys, stats, hits = run(lib.joint_trimmed_join, k, program, params, rows, cols)
    assert status == 0
    q = 2*L*k+1
    xs = [pow(x, L, q)*bounded.RADIX % q for x in axes[:rows]]
    ys = [-pow(y << 8, -L, q)*bounded.RADIX % q for y in axes[ROWS:ROWS+cols]]
    assert keys == xs+[0]*(ROWS-rows)+ys+[0]*(COLS-cols)
    tag = lookup.tag_function(k, params)
    left = [tag(z) % (1 << 30) for z in xs]
    right = [tag(z) % (1 << 30) for z in ys]
    buckets = Counter(z % 1024 for z in right)
    walked = sum(buckets[z % 1024] for z in left)
    aliases = bounded.join(left, right)
    truth = bounded.join(xs, ys)
    assert hits == [i*COLS+j for i, j in truth]
    assert truth == [(i, j) for i, j in aliases
                     if pow((axes[i]*axes[ROWS+j]) << 8, L, q) == q-1]
    batches = (cols+bounded.TILE-1)//bounded.TILE
    calls = 18+h(k)+3+22*(seeds-1)+nodes
    calls += 3*(cols-batches)+batches*(2+h(2*k-1))
    assert stats == [32308, calls+24*len(aliases), 2*nodes, walked, len(aliases), len(truth)]
    saved = 22*(ROWS-rows)+25*(COLS-cols)+(23-batches)*(h(2*k-1)-1)
    assert calls+saved == 75364+h(k)+23*h(2*k-1)
    print("Bits, keys, batches, calls saved before tags, visits, aliases, hits",
          q.bit_length(), rows+cols, batches, saved, walked, len(aliases), len(truth))


def overflow(lib, k):
    """Plant 64 then 65 genuine matches, with a second row of forced false tags."""
    q = 2*L*k+1
    x, y = 40823*59091, 2213*30929*53
    assert max(x, y) < 1 << 32
    assert (x*y << 8) % q == pow(11, k*(2*18537+1), q)
    assert pow(x*y << 8, L, q) == q-1 and pow(y << 8, L, q) != q-1
    internal = 1205
    codes = (c_uint32*(internal+AXES))()
    axes = (c_uint32*AXES)()
    codes[:6] = [SEED | z for z in (2, 40823, 59091, 2213, 30929, 53)]
    codes[6] = 3 | (4 << 16)
    # Other internal code words are products of slot zero with itself.
    codes[internal:internal+2] = [SEED | 1, 1 | (2 << 16)]
    codes[internal+ROWS:internal+ROWS+65] = [6 | (5 << 16)]*65
    axes[:2] = [1, x]
    axes[ROWS:ROWS+65] = [y]*65
    for cols in (64, 65):
        result = run(lib.joint_trimmed_join, k, (codes, axes), (c_uint32*12)(), 2, cols)
        status, _, stats, hits = result
        assert status == (2 if cols > 64 else 0)
        assert stats[3:] == [2*cols, 2*cols, cols]
        assert hits == list(range(COLS+cols-64, COLS+cols))


def inversion_failure(lib, packed, params, rows, cols):
    """An 80-bit pre-mask control passes Euler but has a nonunit in the first tile."""
    # q divides 2^120+1, and (q-1)/2 is a multiple of 240.
    q = (1 << 80)-(1 << 40)+1
    k = (q-1)//(2*L)
    assert q == 2*L*k+1 and pow(2, L*k, q) == 1
    codes, axes = packed[:2]
    assert q % 97 == 0 and 97*512 in axes[ROWS:ROWS+bounded.TILE]
    status, _, stats, _ = run(lib.joint_trimmed_join, k, packed, params, rows, cols)
    internal = len(codes)-AXES
    start = internal+ROWS
    executed = codes[1:internal]+codes[start:start+bounded.TILE]
    calls = 18+h(k)+3+sum(22 if code & SEED else 1 for code in executed)
    # Build the root, scale it, exponentiate, check and stop before descent.
    assert status == 1 and stats[1] == calls+bounded.TILE+h(2*k-1)+1


def verify(program, removed_left, removed_right):
    """Audit a frozen pair of cuts specified by actual axis values."""
    if not __debug__:
        raise RuntimeError("enable host verification assertions")
    packed = compact(program, removed_left, removed_right)
    rows, cols = ROWS-len(removed_left), COLS-len(removed_right)
    rng = Random(20261221476)
    params = (c_uint32*12)(*(rng.randrange(lookup.FIELD) for _ in range(12)))
    positions = [bounded.prime(b, doubled=True) for b in (73, 76, 77, 78, 79, 82)]
    positions.append(bounded.prime(77, True, doubled=True))
    with TemporaryDirectory() as folder:
        lib = bounded.build(folder, doubled=True)
        for fn, extra in ((lib.indexed_join, []), (lib.trimmed_join, [c_uint32]),
                          (lib.joint_trimmed_join, [c_uint32, c_uint32])):
            fn.argtypes = [*lib.bounded.argtypes, POINTER(c_uint32), *extra]
            fn.restype = c_uint32
        joint = lib.joint_trimmed_join
        for k in positions:
            check(lib, k, packed, params, rows, cols)
        k = positions[4]
        assert run(joint, k, program, params, ROWS, COLS) == run(lib.indexed_join, k, program, params)
        assert run(joint, k, packed, params, rows, COLS) == run(lib.trimmed_join, k, packed, params, rows)
        assert run(joint, k, packed, params, ROWS+1, cols)[0] == 4
        assert run(joint, k, packed, params, rows, COLS+1)[0] == 4
        for offset in (1, 7):
            composite = positions[-1]+offset
            status, _, stats, _ = run(joint, composite, packed, params, rows, cols)
            assert status == 3 and stats[1] == 18+h(composite)
        inversion_failure(lib, packed, params, rows, cols)
        private = [y for y, code in zip(RIGHT, program[0][-COLS:], strict=True) if code & SEED]
        singleton = compact(program, removed_left, set(private[:109]))
        assert (COLS-109) % bounded.TILE == 1
        check(lib, positions[0], singleton, params, rows, COLS-109)
        overflow(lib, positions[0])

    # Toy Euler survivor: for L=4, k=504 the batch check is (256 prod y)^4032.
    # Deletion can reverse either decision, even with only units in the batch.
    q = 37*109
    assert pow(2, (q-1)//2, q) == 1
    assert [pow(256*y, q-1, q) == 1 for y in (5*11, 5, 2*5, 2)] == [True, False, False, True]
    print("Joint host checks passed, including singleton tail, composite gates and overflow")
