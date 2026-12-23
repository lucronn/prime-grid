"""Check the linked square-family dispatch, field assignments and launch scripts offline."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
import re
from struct import iter_unpack, pack, unpack_from

from flint import fmpz
import gmpy2 as mp

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import ROW
from gfn_discovery_parity_grid import HIGH, LOW, PRIMES
from gfn_discovery_parity_work import role_counts
from gfn_discovery_shift_order import rejected, schedule
from gfn_family_column import MAPPED_TABLE, REMAPPED, TABLE
from gfn_family_ordinal_link import rows
from gfn_family_ordinal_t4 import sections
from gfn_skip_counts import instructions, opcode


ORIGINAL = "f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342"
SLOT = 40*152*4
SPAN = 1 << 20
LENGTH = 1584


def linked_image(folder):
    """Bind the two constant tables to the module that owns both resident kernels."""
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=7)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=7)
    modules = [sections(path.read_bytes()) for path in folder.glob("*.cubin")]
    assert len(modules) == 3
    resident = None
    for block in listing.split("Function : ")[1:]:
        name = block.split()[0]
        records = ROW.findall(block)
        assert len(records) == len(code[name])
        body = b"".join(pack("<QQ", int(lo, 16), int(hi, 16)) for _, _, lo, hi in records)
        owner, = [m for m in modules if ".text."+name in m]
        assert owner[".text."+name] == body
        if "8pipelineILi" in name:
            assert resident is None or owner is resident
            resident = owner
            bias, = unpack_from("<Q", owner[".nv.constant2."+name])
            assert bias == SLOT+142*4
    image = resident[".nv.constant3"]
    assert len(image) == 2*SLOT
    for index, (name, digest) in enumerate(((TABLE, ORIGINAL), (MAPPED_TABLE, REMAPPED))):
        data = image[index*SLOT:(index+1)*SLOT]
        assert sha256(data).hexdigest() == digest
        source = rows((folder/name).read_text())
        assert len(source) == 40
        for block, physical in zip(source, iter_unpack("<152I", data), strict=True):
            assert len(block) == 142+index
            assert tuple(block) == physical[:len(block)] and not any(physical[len(block):])
    return code, image


def decode(image):
    """Infer the field from each physical half-plane before consulting its preload tag."""
    original = list(iter_unpack("<152I", image[:SLOT]))
    remapped = list(iter_unpack("<152I", image[SLOT:]))
    roles, jobs = Counter(), Counter()
    banks = 0
    for block, table in enumerate(remapped):
        tag = table[142]
        assert not any(table[143:]), "dispatch padding"
        slots = (tag & 15, tag >> 4)
        assert slots[0] < 11 and (slots[1] < 11 or slots[1] == 15)
        used = set()
        for epoch, word in enumerate(table[:142]):
            assert (word ^ original[block][epoch]) & 0xff000003 == 0
            tile, action, slot = word >> 24, word & 3, (word >> 2) & 1
            roles[("idleI", "F", "I")[action]] += 16
            if action:
                plane, half = divmod((word << 1) & 0x1ffc010, 16384)
                page, field = divmod(plane, 11)
                assert page < 128 and half in (0, 16)
                assert field == (word >> 4) & 15
                assert slots[slot] == field, "misdirected field"
                used.add(slot)
                jobs[action, field] += 1
            else:
                assert word & 0xffffff == 0
            if tile == 0:
                roles["seed"] += 1
                roles["skip"] += 15
            else:
                roles["idleC" if tile == 255 else "C"] += 16
        assert used == ({0} if slots[1] == 15 else {0, 1})
        banks += len(used)
    assert banks == 78
    assert jobs == {(a, q): 256 for a in (1, 2) for q in range(11)}
    assert roles == dict(F=45056, I=45056, idleI=768, seed=32, skip=480, C=65024, idleC=25344)
    assert roles.total() == 142*40*32
    other = role_counts([block[:142] for block in remapped])
    assert other.pop("entry") == 1280
    other["seed"] = other.pop("B")//16
    other["skip"] = 15*other["seed"]
    assert other == roles

    old = [[b[i] for b in original] for i in range(142)]
    new = [[b[i] & ~4 for b in remapped] for i in range(142)]
    for before, after in zip(old, new, strict=True):
        assert sorted(w & 0xffffff for w in before) == sorted(w & 0xffffff for w in after)
    assert schedule(old) == schedule(new)
    return roles


def controls(image):
    # Change only the selector of a live job with two genuinely loaded roots.
    bad = bytearray(image)
    first = unpack_from("<152I", bad, SLOT)
    assert first[142] >> 4 < 11
    epoch = next(i for i, w in enumerate(first[:142]) if w & 3)
    bad[SLOT+4*epoch] ^= 4
    rejected(lambda: decode(bad), "misdirected field")
    bad = bytearray(image)
    bad[SLOT+4*143] = 1
    rejected(lambda: decode(bad), "dispatch padding")


def column_direction(body, action, barrier):
    """Identify direction from the position of all eight butterflies relative to the barrier."""
    bars = [line for line in body if opcode(line) == "BAR.SYNC"]
    assert bars == [barrier]
    split = body.index(barrier)
    shuffles = [i for i, line in enumerate(body) if opcode(line) == "SHFL.BFLY"]
    assert len(shuffles) == 8
    assert all((i < split) == (action == 1) for i in shuffles), "column direction"


def preload(body, stride):
    """Decode the initial 640 lanes, including the holes in each 320-lane slot."""
    end = body.index("BAR.SYNC 0x0")
    assert body[end-1] == "BSYNC B0"
    assert body[5].endswith(", 0x280, PT") and target(body[6]) == end-1
    assert body[7].endswith(", 0x260") and body[9].endswith(", c[0x2][0x0]")
    assert re.fullmatch(r"LDC R\d+, c\[0x3\]\[R\d+\]", body[12])
    assert ", 0x2, RZ" in body[13] and body[14].startswith("SHF.R.U32.HI ")
    assert ", 0xf, RZ, 0xc0," in body[15] and body[16].endswith(", 0xf, PT")
    assert body[17].startswith("@!P0 BRA ") and target(body[17]) == end-1
    assert ", -0x140," in body[18] and f", {stride//16:#x}," in body[19]
    bounds = [int(s.split(", ")[-2], 16) for s in body[20:end] if s.startswith("ISETP.")]
    assert bounds == ([35, 237] if stride == 4368 else [35, 51, 59, 237])
    assert any(s.endswith(", -0x40, RZ") for s in body[20:end])
    stores = Counter(int(re.search(r"\.X16\+(0x\w+)\]", s)[1], 16)
                     for s in body[:end] if s.startswith("STS.128 "))
    assert stores == {0xb1c0: 1, 0xaff0: 1, **({0xc0a0: 2} if stride == 4752 else {})}
    # Address the destination as the native X16 stores do. The wing lanes
    # fill the end of Compact, after the twins at offsets 560 through 4367.
    for slot in range(2):
        addresses = set()
        for lane in range(320):
            if lane < 35:
                origin = 0xb1c0
            elif stride == 4752 and lane < 59:
                origin = 0xc0a0
            elif 64 <= lane < 302:
                origin = 0xaff0
            else:
                continue
            addresses.add(origin+stride*slot+16*lane)
        start = 45504+slot*stride
        assert addresses == set(range(start, start+stride, 16))


def pipeline(body, stride):
    preload(body, stride)
    tag, load = [i for i, s in enumerate(body) if s.startswith("LDC ")]
    assert tag == 12 and body[load].endswith("+0x5f00]")
    assert body[load-3].endswith(", 0x200, PT") and ", 0x260," in body[load-1]
    word = body[load].split()[1].rstrip(",")
    d = load+1
    assert body[d].startswith("@!P0 BRA ") and body[d+2].startswith("@!P0 BRA ")
    assert body[d+1] == f"ISETP.GE.AND P0, PT, {word}, RZ, PT"
    assert body[d+3].endswith(f", RZ, 0x18, {word}")
    assert body[d+6].endswith(", RZ, PT") and body[target(body[d+7])] == "BSYNC B1"
    assert ", 0x1ff, RZ," in body[d+8] and body[d+11].endswith(", 0x1f, PT")
    assert body[target(body[d+12])] == "BSYNC B2"
    column, end = target(body[d]), target(body[d+2])
    assert body[end] == "BSYNC B0" and body[end+2].endswith(", 0x8e, PT")
    assert body[end+3] == "@P0 EXIT" and opcode(body[end+8]) == "BRA.U"
    loop = target(body[end+8])
    assert target(body[loop+1]) == load-5

    first, second = [i for i in range(column, column+16) if opcode(body[i]) == "BRA"]
    assert body[first].startswith("@!P0 BRA ") and body[second].startswith("@P0 BRA ")
    assert target(body[second]) == end
    tests = "\n".join(body[column:second])
    action, = re.findall(rf"LOP3.LUT (R\d+), {word}, 0x3, RZ, 0xc0,", tests)
    order = re.findall(rf"ISETP.NE.AND P0, PT, {action}, 0x([12]), PT", tests)
    assert sorted(order) == ["1", "2"] and body[second-1].endswith(f", 0x{order[1]}, PT")
    shift, = re.findall(rf"SHF.R.U32.HI (R\d+), RZ, 0x2, {word}\b", tests)
    bit, = re.findall(rf"LOP3.LUT (R\d+), {shift}, 0x1, RZ, 0xc0,", tests)
    bank, = re.findall(rf"IMAD (R\d+), {bit}, {stride:#x}, RZ", tests)
    offset, = re.findall(rf"SHF.L.U32 (R\d+), {word}, 0x1, RZ", tests)
    assert f", {offset}, 0x1ffc010, RZ, 0xc0," in tests
    for value, jumps in zip(order, ([first], []), strict=True):
        path = [body[i] for i in visit(body, column, end, jumps)]
        assert any(f"[{bank}+0xb1c0]" in s for s in path)
        counts = Counter(map(opcode, path))
        assert counts["LDG.E.SYS"] == counts["STG.E.SYS"] == 16
        column_direction(path, int(value), "BAR.SYNC 0x1, 0x200")
    idle = visit(body, column, end, [second])
    assert idle[-1] == second


def field_plan(folder):
    """Recover the radix from six centered residues, without the generation mask."""
    header = (folder/"gfn_oriented.cuh").read_text()
    values, = re.findall(r"constexpr U primes\[\] = \{([\d, ]+)\}", header)
    primes = tuple(map(int, values.split(",")))
    assert len(set(primes)) == len(primes) == 11 and primes[5:] == PRIMES[:6]
    assert set(primes[:5]) <= set(PRIMES[6:])
    plans = (folder/"gfn_discovery_direct_plan.h").read_text()
    residues = re.findall(r"return \{\{([\d, ]+)\}, \{\}, \{\}, true, \{\}, \{([-\d, ]+)\}", plans)
    assert len(residues) == 2 and residues[0] == residues[1] and residues[0][0] == values
    radix, modulus = 0, 1
    for q, residue in zip(primes[5:], map(int, residues[0][1].split(",")), strict=True):
        assert 2*abs(residue) < q
        radix += modulus*((residue-radix)*pow(modulus, -1, q) % q)
        modulus *= q
    assert LOW <= radix <= HIGH < modulus
    layout = (folder/"gfn_pair_transform.cuh").read_text()
    assert layout.count("const int field = blockIdx.y;") == 2
    assert layout.count("const Bank* table = roots+field;") == 2
    assert "detail::make_roots(table.data()+j,primes[j]);" in layout
    wings = re.findall(r"case (\d+)u: wings_base = (\d+)u; wings_step = (\d+)u;", layout)
    octets = re.findall(r"case (\d+)u: octet_weight = (\d+)u;", layout)
    if folder.name == "base":
        assert radix == 484*prod(primes[:5]) and not wings and not octets
        return radix, primes, 0
    assert tuple(q for q in primes[:5] if radix % q) == primes[:3]
    assert tuple(q for q in PRIMES[6:11] if q not in primes[3:5])[:3] == primes[:3]
    assert tuple(int(q) for q, _, _ in wings) == primes[:3]
    assert tuple(int(q) for q, _ in octets) == primes[:3]
    for (q, base, step), (_, undo) in zip(wings, octets, strict=True):
        q, base, step = int(q), int(base), int(step)
        assert 0 < base < q and step == radix % q
        assert int(undo)*pow(step, 8, q) % q == 1
    rule = "("+" || ".join(f"q=={p}" for p in primes[:3])+")"
    assert layout.count(rule) == 3
    if folder.name.endswith("_index"):
        assert "terminal(x,q,table,start,field<3);" in layout and "if (rotated)" in layout
        assert all(f"primes[{j}]=={p}u" in layout for j, p in enumerate(primes))
    else:
        assert f"if ({rule})" in layout and "terminal(x,q,table,start);" in layout
    return radix, primes, 3


def host(folder, stride):
    dispatch = (folder/"gfn_aligned_octet_dispatch.cuh").read_text()
    for term in ("dispatch_words[1][id][epochs]", "dispatch_words[1][id][epoch]",
                 "if (epoch) grid.sync();", "epochs = 142;", "words_per_block = 152;",
                 "offsetof(Staged,banks)==45504", f"sizeof(Staged)=={45504+2*stride}",
                 "job.action==1) column<false>", "job.action==2) column<true>"):
        assert term in dispatch
    link = (folder/"gfn_family_column_link.cu").read_text()
    for a in (1, 3):
        assert f"Kernel s{a}() {{ return ring::pipeline<{a}>; }}" in link
    assert "advance(data, factors, 1584, true);" in (folder/"square.cu").read_text()
    segment = (folder/"gfn_discovery_parity_segment.cuh").read_text()
    enqueue = segment[segment.index("inline void enqueue"):segment.index("inline void advance")]
    position = 0
    for term in ("columns(256, pair_transform::fields)", "rows(512, pair_transform::fields)",
                 "if (!i || !cooperative)", "columns<false><<<columns, 512>>>",
                 "middle<<<rows, 256>>>", "if (cooperative && i+1 < count)",
                 "multipliers[i] == 3 ? column_entry::s3() : column_entry::s1()",
                 "cudaLaunchCooperativeKernel(", "columns<true><<<columns, 512>>>",
                 "if (multipliers[i] == 3)", "carry<3><<<", "else", "carry<1><<<",
                 "std::swap(engine.parity, engine.next)"):
        position = enqueue.index(term, position)+len(term)
    assert enqueue.count("<<<") == 5 and enqueue.count("cudaLaunchCooperativeKernel(") == 1
    direct = (folder/"gfn_discovery_direct_exit.cuh").read_text()
    assert "threads = 256, payload = threads-2" in direct and "blocks==8257" in direct
    final = (1 << 21)-8256*254
    assert 8-(final+2+31)//32 == 3


def audit(folder):
    radix, primes, corrected = field_plan(folder)
    stride = 4752 if corrected else 4368
    host(folder, stride)
    code, image = linked_image(folder)
    roles = decode(image)
    controls(image)
    for a in (1, 3):
        resident, = [s for name, s in code.items() if f"8pipelineILi{a}E" in name]
        pipeline(resident, stride)
        exit_body, = [s for name, s in code.items() if f"direct_exit5carryILi{a}E" in name]
        assert exit_body.index("@P0 EXIT") < exit_body.index("EXIT")
    for inverse in (0, 1):
        lines, = [s for name, s in code.items() if f"columnsILb{inverse}E" in name]
        column_direction(lines[:lines.index("EXIT")], 1+inverse, "BAR.SYNC 0x0")
    middle, = [s for name, s in code.items() if "6middle" in name]
    assert any(s.endswith("SR_CTAID.Y") for s in middle)
    rotated = corrected*512*8
    ordinary = (11-corrected)*512*8
    assert rotated+ordinary == 11*256*16 == roles["F"] == roles["I"]
    print(folder.name, "radix", radix, "middle corrected/ordinary", rotated, ordinary,
          "resident roles", dict(roles), "rejected selector and padding faults")
    return radix, primes, corrected


def bits_from_plan(radix, primes, corrected):
    """Rebuild the public high bits from the radix and the distinct odd factors."""
    if corrected:
        shift = (radix & -radix).bit_length()-1
        odd = isqrt(radix >> shift)
        assert odd**2 << shift == radix and odd % prod(primes[3:5]) == 0
        small = odd//prod(primes[3:5])
        w = prod(primes[3:5])**2
        for p, _ in fmpz(small).factor():
            power = int(p)
            while power < 1 << 37:
                power *= int(p)
            w *= power
    else:
        w = prod(primes[:5])**2*11**11
    assert pow(radix, 16, w) == 0
    heads = []
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=SPAN+192, round=rounding):
            x = mp.mpfr(radix)**(1 << 21)/(2*w)
            mantissa, scale = x.as_mantissa_exp()
            heads.append((mantissa.bit_length()+scale, mantissa.digits(2)[:SPAN+1]))
    assert heads[0] == heads[1]
    return heads[0][1][1:]


def script(label, plan):
    bits = bits_from_plan(*plan)
    assert len(bits) == SPAN
    first = (len(bits)-1) % LENGTH+1
    assert first == 1552
    intervals = [bits[:first]]+[bits[i:i+LENGTH] for i in range(first, SPAN, LENGTH)]
    assert len(intervals) == 662 and all(len(s) % 2 == 0 for s in intervals)
    resident = Counter()
    exits = Counter()
    for s in intervals:
        resident.update(s[:-1])
        exits[s[-1]] += 1
    assert resident+exits == Counter(bits)
    launches = SPAN+resident.total()+3*exits.total()
    assert launches == 2_098_476
    mixed = []
    for i in (28, 28+LENGTH):
        section = bits[i:i+LENGTH]
        ones = section[:-1].count("1")
        last = 1+2*int(section[-1])
        mixed.append((LENGTH-1-ones, ones, last))
    if label == "base":
        assert [n+(last == 3) for _, n, last in mixed] == [800, 812]
    print(label, "script SHA256", sha256(bits.encode()).hexdigest(),
          "launches", launches, "resident 1/3", resident["0"], resident["1"],
          "exit 1/3", exits["0"], exits["1"], "mixed (resident1, resident3, exit)", mixed)


def main(root):
    plans = {name: audit(root/name) for name in ("base", "low", "high", "low_index", "high_index")}
    assert plans["low"][0] < plans["high"][0]
    for name, shift in (("low", 2), ("high", 3)):
        assert plans[name] == plans[name+"_index"]
        assert plans[name][0] % (2 << shift) == 1 << shift
    for name in ("base", "low", "high"):
        script(name, plans[name])
    calls = LENGTH-1
    print("Per interval F/M/resident/I/exit", 1, LENGTH, calls, 1, 1,
          "launches", 2*LENGTH+2, "CTA epochs", calls*40*142,
          "grid synchronizations", calls*141, "exit warps", 8257*8, "short", 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable dispatch verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    main(parser.parse_args().root.resolve())
