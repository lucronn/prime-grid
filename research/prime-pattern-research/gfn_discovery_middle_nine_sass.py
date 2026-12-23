"""Compare the integrated K and compact middle kernels with their sm_75 images."""

from hashlib import sha256
from pathlib import Path
import re

from gfn_discovery_middle_reuse_sass import ROW, SYMBOLS as OLD_SYMBOLS, _profile


SYMBOLS = {
    "K": OLD_SYMBOLS["K"],
    "B": "_ZN15plain_transform6detail6middleEPjPKN16folded_transform4BankE",
    "N": "_ZN15minus_transform6detail6middleEPjPKN16folded_transform4BankE",
}
FIELDS = ("visits", "spacing", "waits", "root_sectors", "root_bytes", "hash")
EXPECTED = {
    "K": (1327, 2825, 61, 49, 520, "f875c9d04cd0040a91ffb6cf9e5296d005c98bcf1a64dd872b8f33d0d40450f1"),
    "B": (1378, 2914, 54, 49, 520, "029b3f2002c2af0ba484ebd27bc6b0fdd6cd80969277c7615d35f31131a03e2d"),
    "N": (1377, 2954, 57, 46, 504, "82d02939f8a7d3bf3aabd4b16c92fc533e6699f3a9d1e6ebe87894bde86479b9"),
}


def summarize(listing: str) -> dict:
    """Read exactly one definition per arm from cuobjdump --dump-sass."""
    blocks = listing.split("Function : ")[1:]
    result = {}
    for arm, symbol in SYMBOLS.items():
        matching = [block for block in blocks if block.partition("\n")[0].strip() == symbol]
        if len(matching) != 1:
            raise ValueError(f"found {len(matching)} definitions of middle kernel {arm}")
        result[arm] = _profile(matching[0])
    return result


def verify(summary: dict) -> list[str]:
    """Return differences from the instructions, control words and traffic on both plans."""
    drift = [f"unexpected kernel {arm}" for arm in summary.keys()-SYMBOLS.keys()]
    for arm, values in EXPECTED.items():
        row = summary.get(arm, {})
        for field, expected in zip(FIELDS, values, strict=True):
            if row.get(field) != expected:
                drift.append(f"{arm} {field} expected {expected}, observed {row.get(field)}")
    return drift


def self_test(root: Path, control: Path):
    """Use each original module to check the bytes, changing only the symbol in the listing."""
    standalone = "_ZN14pair_transform6detail6middleEPjPKNS_4BankE"
    for case in ("484", "538"):
        folders = {"K": control/(case+"_skipped"), "B": root/"built"/(case+"_skipped"),
                   "N": root/"tested"/(case+"_skipped_negate")}
        sections = {}
        for arm, folder in folders.items():
            blocks = (folder/"parity/assembly.txt").read_text().split("Function : ")[1:]
            block, = [b for b in blocks if b.startswith(standalone+"\n")]
            words = re.findall(r"/\* 0x([0-9a-f]{16}) \*/", block)
            raw = b"".join(bytes.fromhex(word)[::-1] for word in words)
            assert (folder/"parity/square.cubin").read_bytes().count(raw) == 1
            assert sha256(raw).hexdigest() == EXPECTED[arm][-1]
            sections[arm] = "Function : "+SYMBOLS[arm]+block[len(standalone):]
        listing = "".join(sections.values())
        assert not verify(summarize(listing))
        print(case, "K/B/N machine bytes, control words and root traffic matched")

    for arm, section in sections.items():
        for invalid in (listing.replace(section, ""), listing+section):
            try:
                summarize(invalid)
            except ValueError:
                continue
            raise AssertionError(f"accepted missing or duplicate middle kernel {arm}")

        # Mutate a low instruction bit and a spacing bit independently.
        first = ROW.search(section)
        for group, bit in ((3, 0), (4, 41)):
            start, end = first.span(group)
            word = int(first[group], 16) ^ (1 << bit)
            changed = section[:start]+f"{word:016x}"+section[end:]
            observed = summarize(listing.replace(section, changed))
            assert observed[arm]["hash"] != EXPECTED[arm][-1] and verify(observed)
            assert (observed[arm]["spacing"] != EXPECTED[arm][1]) == (group == 4)
    print("Rejected 12 missing, duplicate, instruction and scheduling mutations")


if __name__ == "__main__":
    from argparse import ArgumentParser

    if not __debug__:
        raise RuntimeError("Enable the machine code checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("control", type=Path)
    args = parser.parse_args()
    self_test(args.root, args.control)
