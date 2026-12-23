"""Build equal-input sm_75 compact parity carries with two shared quotient layouts."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import gfn_direct_sass as native


ARMS = ("compact_one", "compact_four", "row_one", "row_four")
BASE_DIGEST = {
    "one": "385a41b736ca02fb46b83ab1e677ad3ae967b234952ecccc145c0418a701031a",
    "four": "01508a5ba66994b9a3ad4dc0c27902fe35f8bd6a79eef07292fb705f0b856196",
}


def row_layout(source):
    """Give each warp its own 33 slots for each of the eleven residues and parity."""
    from gfn_five_sources import _replace

    source = _replace(source, """// Positions 0..511 carry intra-warp values. Each row end goes into
// one of two additional banks, alternated after the grid barrier.""",
                      """// Slots 0 and 32 of each row take turns storing the incoming
// and outgoing edge, keeping the quotient exchange within one warp.""")
    source = _replace(source, "entries = threads+2*warps", "entries = threads+warps")
    source = _replace(source, "U edge_parity[2*warps];", "U bits[entries];")
    source = _replace(source, "sizeof(CarryStorage) == 24256", "sizeof(CarryStorage) == 25536")
    source = _replace(source, "threads+warps+lane/2", "33*(lane/2)")
    source = _replace(source, "            a.edge_parity[edge-threads] = z.parity;\n", "")
    source = _replace(source, "    for (int j=0; j<fields; ++j) a.words[j][p] = z.z[j];",
                      """    for (int j=0; j<fields; ++j) a.words[j][p] = z.z[j];
    a.bits[p] = z.parity;""")
    source = _replace(source, """    const int edge = threads+(t&1)*warps+warp;
    const int out = col == 31 ? edge : lane;
    const int prior = col == 0 ? (edge^warps) : lane-1;""",
                      """    const int base = lane+warp;
    const int swap = (t&1)*32;
    const int out = base+1-(col==31 ? swap : 0);
    const int prior = base+(col==0 ? swap : 0);""")
    return _replace(source, """    if (col==31) a.edge_parity[edge-threads] = z.parity;
    __syncthreads();
    Quotient previous;
    const U prior_bit = __shfl_up_sync(0xffffffffu,z.parity,1);
    previous.parity = col ? prior_bit : a.edge_parity[prior-threads];""",
                    """    __syncwarp(0xffffffffu);
    Quotient previous;
    previous.parity = a.bits[prior];""")


def sources(arm):
    import gfn_skip_slope_kernel as kernel

    variant, point = arm.split("_")
    data = kernel.sources(point)
    assert set(data) == set(kernel.ring.FILES)
    assert fingerprint(data) == BASE_DIGEST[point]
    if variant == "row":
        name = kernel.ring.HEADER
        data[name] = row_layout(data[name])
    else:
        assert variant == "compact"
    return data


def fingerprint(data):
    manifest = "".join(f"{name} {sha256(data[name].encode()).hexdigest()}\n" for name in sorted(data))
    return sha256(manifest.encode()).hexdigest()


def stage(root, check):
    for arm in ARMS:
        folder = root/arm
        data = sources(arm)
        if not check:
            folder.mkdir()
        for name, content in data.items():
            if not check:
                (folder/name).write_text(content)
            assert (folder/name).read_bytes() == content.encode()
        print(arm, fingerprint(data))


def check_banks():
    from gfn_ring_banks import offsets, wavefronts

    # Store the prior row's last position as the input edge for tile zero.
    for block in range(32):
        stored = [None]*528
        for warp in range(16):
            stored[33*warp] = ((block*16+warp)*4096-1) % (1 << 21)
        for tile in range(128):
            for warp in range(16):
                first = (block*16+warp)*4096+tile*32
                put, get = offsets(warp, tile)
                assert set(put+get) == set(range(33*warp, 33*warp+33))
                assert wavefronts(put, 1) == wavefronts(get, 1) == 1
                for i, offset in enumerate(put):
                    stored[offset] = first+i
                for i, offset in enumerate(get):
                    assert stored[offset] == (first+i-1) % (1 << 21)
    # One abstract request per plane, independent of compiler predication.
    conflicts = 0
    for tile in (0, 1):
        for warp in range(16):
            edge = 512+tile*16+warp
            middle = list(range(32*warp, 32*warp+31))
            conflicts += wavefronts(middle+[edge], 1)+wavefronts([edge^16]+middle, 1)
    assert conflicts == 126
    print("Regular quotient and parity shared wavefronts", (conflicts*11+64)*32*64, 64*12*32*64)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source checks")
    cli = ArgumentParser(description=__doc__)
    actions = cli.add_subparsers(dest="action", required=True)
    for name in ("stage", "check", "build"):
        command = actions.add_parser(name)
        command.add_argument("root", type=Path)
        if name == "build":
            command.add_argument("toolkit", type=Path)
    args = cli.parse_args()
    if args.action == "build":
        native.build(args.root, args.toolkit, ARMS)
    else:
        stage(args.root, args.action == "check")
        check_banks()
