"""Static sm_75 schedules and root traffic for the combined K/N/B trial."""

from hashlib import sha256
import re


SYMBOLS = {
    "K": "_ZN16folded_transform6detail6middleEPjPKNS_4BankE",
    "N": "_ZN15reuse_transform6detail6negateEPjPKN16folded_transform4BankE",
    "B": "_ZN15reuse_transform6detail4bothEPjPKN16folded_transform4BankE",
}
ROW = re.compile(r"/\*([0-9a-f]+)\*/\s+([^;\n]+);\s+"
                 r"/\* 0x([0-9a-f]{16}) \*/\s+/\* 0x([0-9a-f]{16}) \*/")
WIDTHS = {"LDG.E.SYS": 4, "LDG.E.64.SYS": 8, "LDG.E.128.SYS": 16}
DEEP = {"+0xb3380]", "+0x133380]", "+0x1b3380]"}


def _traffic(body):
    # The common data image accounts for sixteen scalar loads. Each other
    # load touches one sector except the three lane-private deep planes.
    widths, deep = [], []
    for line in body:
        op = line.split()[int(line.startswith("@"))]
        if op.startswith(("BRA", "BRX", "CALL", "JMP", "RET", "EXIT")) and line != "EXIT":
            raise ValueError("unsupported middle control flow: "+line)
        if not op.startswith("LDG."):
            continue
        width = WIDTHS.get(op.replace(".CONSTANT", "").replace(".U.", "."))
        if not width or line.startswith("@"):
            raise ValueError("unsupported middle load: "+line)
        widths.append(width)
        if width == 4 and line.endswith(tuple(DEEP)):
            deep.append(line[line.rindex("+"):])
    if len(deep) != 3 or set(deep) != DEEP or widths.count(4) < 19:
        raise ValueError("unrecognized middle data or deep root loads")
    return len(widths)-16+3*len(deep), sum(widths)-16*4


def _profile(block):
    rows = ROW.findall(block)
    if '"EF_CUDA_SM75 ' not in block or not rows or block.count("/*") != 3*len(rows):
        raise ValueError("incomplete sm_75 middle listing")
    code, controls = [], []
    digest = sha256()
    for address, line, low, high in rows:
        if int(address, 16) != 16*len(code):
            raise ValueError("noncontiguous middle code at "+address)
        code.append(line.strip())
        controls.append(int(high, 16))
        # Hash the actual instruction bytes, including scheduling and padding.
        digest.update(int(low, 16).to_bytes(8, "little"))
        digest.update(controls[-1].to_bytes(8, "little"))
    if code.count("EXIT") != 1:
        raise ValueError("expected a single middle EXIT")
    visits = code.index("EXIT")+1
    if code[visits:visits+1] != ["BRA "+hex(16*visits)] or any(x != "NOP" for x in code[visits+1:]):
        raise ValueError("unexpected middle exit padding")
    sectors, lane_bytes = _traffic(code[:visits])
    active = controls[:visits]
    return dict(visits=visits, spacing=sum(word >> 41 & 15 for word in active),
                waits=sum(bool(word >> 52 & 63) for word in active),
                root_sectors=sectors, root_bytes=lane_bytes, hash=digest.hexdigest())


def summarize(listing: str) -> dict:
    """Read cuobjdump --dump-sass. Root sectors are per warp and bytes per lane."""
    arms = {name: arm for arm, name in SYMBOLS.items()}
    result = {}
    for block in listing.split("Function : ")[1:]:
        arm = arms.get(block.partition("\n")[0].strip())
        if arm:
            if arm in result:
                raise ValueError("duplicate middle symbol "+arm)
            result[arm] = _profile(block)
    if result.keys() != SYMBOLS.keys():
        raise ValueError("missing middle symbols "+" ".join(sorted(SYMBOLS.keys()-result.keys())))
    return result


def verify(summary: dict) -> list[str]:
    """Report drift from the matching d484 and d538 standalone cubins."""
    expected = {
        "K": (1327, 2825, 61, 49, 520, "f875c9d04cd0040a91ffb6cf9e5296d005c98bcf1a64dd872b8f33d0d40450f1"),
        "N": (1275, 2786, 55, 46, 504, "531f8daa75a8b987bbd9450164c99a803829ea010e1c9f04e988e06e998c6c2b"),
        "B": (1286, 2746, 55, 42, 440, "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21"),
    }
    fields = ("visits", "spacing", "waits", "root_sectors", "root_bytes", "hash")
    drift = []
    for arm, values in expected.items():
        row = summary.get(arm, {})
        for field, value in zip(fields, values):
            if row.get(field) != value:
                drift.append(f"{arm} {field} expected {value}, observed {row.get(field)}")
    return drift
