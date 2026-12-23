"""Verify the three linked sm_75 dot middles and count one-poll staged intervals."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

from gfn_discovery_middle_reuse_sass import _profile
from gfn_discovery_parity_work import percent
from gfn_family_column_forty import ENDS, REFERENCE
from gfn_family_column_review import CANONICAL, SYMBOL
from gfn_family_gauge_sass import traffic
from gfn_family_ordinal_t4 import sections
from gfn_family_quartet_audit import native, pipeline, standalone, symbols, weighted
from gfn_fourth_link_cost import BASE, LENGTH
from gfn_skip_counts import MIDDLE, opcode


ARMS = {"BM": "both", "CM": "chain", "AM": "alternate"}
CHAIN = "d732156ab76b0c4eccc66041bacb858d99917035e63ad51c9d707bac72a78558"
MIDDLE_CONSTANTS = bytes.fromhex("0000008000000000ffffff7f00000000")
SPAN = 1 << 20


def linked_names():
    names = {key: value for key, value in symbols().items() if not key.startswith("Q")}
    for key, arm in ARMS.items():
        names[key] = names["BM"].replace("4both", f"{len(arm)}{arm}")
    return names


def check_modules(folder, names):
    """Verify the dot constants and normalize only the column compiler's path tag."""
    files = list(folder.glob("*.cubin"))
    assert len(files) == 3
    images = [file.read_bytes() for file in files]
    middle, = [sections(data) for data in images if b".text._ZN15reuse_transform" in data]
    for key in ARMS:
        assert middle[".nv.constant2."+names[key]] == MIDDLE_CONSTANTS
    image, = [data for data in images if b".text._ZN8resident8pipeline" in data]
    tag, = SYMBOL.finditer(image)
    assert tag.span(1) == (3169, 3177)
    assert sha256(image[:3169] + b"00000000" + image[3177:]).hexdigest() == CANONICAL


def middle_hash(name, block, code, counts):
    """Count the straight-line path twice and include controls and padding in the hash."""
    row = _profile(block)
    assert tuple(row[k] for k in ("visits", "spacing", "waits")) == counts
    body = code[:row["visits"]]
    barriers = [line for line in body if opcode(line).startswith(("BAR.", "WARPSYNC"))]
    assert barriers == ["BAR.SYNC 0x0"] * 2
    assert not any(opcode(line).startswith(("LDL", "STL", "BSSY", "BSYNC")) for line in body)
    loads = traffic(body, "shared_both")
    assert loads["widths"] == {4: 4, 8: 5, 16: 24}
    for key, expected in (("root_sectors", 42), ("root_bytes", 440)):
        assert row[key] == loads[key] == expected
    print(name, "raw text SHA256", row["hash"])
    if name == "chain":
        assert row["hash"] == CHAIN
    return row["hash"]


def account(mode, values, reference):
    """Include entry, final carry and short last warps on each interval."""
    ports = weighted((MIDDLE, values["BF"]), (MIDDLE, values["BI"]))
    # Both choices at every boundary and both final multipliers have equal costs.
    assert values["B1"] == values["B3"] and values["E1"] == values["E3"]
    boundary = values["B1"]
    end = weighted((1, ports), (1, values["E1"]))
    assert end == ENDS

    def interval(arm, steps):
        return weighted((steps*MIDDLE, values[arm]), (steps-1, boundary), (1, end))

    def compare(label, totals, changed):
        base = totals["BM"]
        print(mode, label, "B", base)
        for key in ("CM", "AM"):
            # A middle grid is 512 rows by eleven fields with eight warps per block.
            saved = tuple(x-y for x, y in zip(base, totals[key], strict=True))
            assert saved == tuple(changed * 512 * 11 * 8 * (x-y)
                                  for x, y in zip(values["BM"], values[key], strict=True))
            print(mode, label, ARMS[key], totals[key], "saved", saved,
                  "reduction %", percent(base, totals[key]))

    assert interval("BM", LENGTH) == reference
    for width, entry in ((LENGTH, 1552), (2442, 958)):
        full, remainder = divmod(SPAN-1, width)
        assert remainder+1 == entry
        initial = {key: interval(key, entry) for key in ARMS}
        repeated = {key: interval(key, width) for key in ARMS}
        compare(f"entry {entry}", initial, entry)
        compare(f"interval {width}", repeated, width)
        whole = {}
        eligible = {}
        for key in ARMS:
            whole[key] = weighted((1, initial[key]), (full, repeated[key]))
            eligible[key] = weighted((1, initial["BM"]), (full, repeated[key]))
            # Independently count calls over the whole span without expanding intervals.
            assert whole[key] == weighted((SPAN*MIDDLE, values[key]), (SPAN-full-1, boundary),
                                          (full+1, end))
        compare(f"span {entry} + {full} x {width}", whole, SPAN)
        compare(f"span {width} with B entry", eligible, SPAN-entry)


def audit(folder: Path):
    """Check the emitted executable and return the middle text digests by kernel name."""
    if not __debug__:
        raise RuntimeError("Enable native verification assertions")
    names = linked_names()
    check_modules(folder, names)
    kernels, counts, epochs = native(folder, names)
    listing = (folder/"assembly.txt").read_text().split("Function : ")[1:]
    blocks = {block.split()[0]: block for block in listing}
    print("Linked device entries", len(blocks), "schedule columns: visits, spacing, waits")
    digests, work, peak = {}, {}, {}
    for name, (code, clock) in kernels.items():
        if name in ("B1", "B3"):
            total, peak[name] = pipeline(folder, name, code, clock, counts, epochs)
            work[name] = total[:3]
        else:
            work[name] = peak[name] = standalone(name, code, clock)[:3]
            if name in ARMS:
                arm = ARMS[name]
                digests[arm] = middle_hash(arm, blocks[names[name]], code, work[name])
    account("sum", work, BASE)
    # Replace the K middle with B in both historical totals. The difference
    # between peak and sum comes entirely from the staged resident boundaries.
    bound = weighted((1, BASE), (-1, REFERENCE[0]), (1, REFERENCE[1]))
    account("peak", peak, bound)
    return digests


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    audit(parser.parse_args().folder)
