"""Check the paired sm_75 modules before timing and replay their receipt offline."""
from hashlib import sha256
from pathlib import Path
import re
from struct import pack, unpack_from


Z = 596_303_557_241
DISPATCH = "dc9eea20550ff74e4e19e71147eed0dca1f3cf7282cf085ab289bb8d8b9e67c5"
# The audited gfn_fourth_link builds use the same text across the three
# fourth-power radices for the middle and exterior transforms only.
TEXT = {
    "K.middle": "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21",
    "K.forward": "fed2211b4274101bf432a489620b8a8f8a087236d3292d55997f744a2d63ce17",
    "K.inverse": "54aab221cfa576782a01cd4fa8dae00baddb0e8ea4afdbc608a6b085829c6769",
    "K.exit1": "d2e432c40dfefb6c0ad899e159375e7cf7c0328b7c683e442578bd629e68b5de",
    "K.exit3": "0444d9d8042a01441125226da65b6570779317c221c62d21ad5ba41cb773fc88",
    "K.pipeline1": "817411b7ed3611effdf876c6297dda88fc54a55eda87833ea3200d4ad7fd575b",
    "K.pipeline3": "a19a04dabbfb9d00ce321bcd4d0cbec0b57b3abee3e68af1f18872219dd612a2",
    "B.middle": "64c73dd1c23d36954f4c05277a0f47797048b36aa7149a1ca0f69d637d433801",
    "B.forward": "5635811065c073083d179d11b501d2f0d07a61f66ac869295eaa8decb8fdf16a",
    "B.inverse": "400e15e0005deaf00a5d29e2acd69799ca6128e1c7dcd42e214f3f8362e45313",
}
STEMS = {
    "middle": "14pair_transform6detail6middleE",
    "forward": "14pair_transform6detail7columnsILb0EEE",
    "inverse": "14pair_transform6detail7columnsILb1EEE",
    "exit1": "11direct_exit5carryILi1EEE",
    "exit3": "11direct_exit5carryILi3EEE",
    "pipeline1": "4ring8pipelineILi1EEE",
    "pipeline3": "4ring8pipelineILi3EEE",
}
PREFIXES = {arm+"."+role: "_ZN"+namespace+stem
            for arm, namespace in (("K", "7control"), ("B", "8proposal"))
            for role, stem in STEMS.items()}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def constants(radix):
    # The last six direct::Plan rows use (center(-C*w,q), w, a*cofactor*w).
    # Their paired correction is the product of the first two entries, for
    # either multiplier. The second weights are fixed for the rotated fields.
    fields = (1_103_626_241, 1_102_053_377, 1_099_431_937, 1_095_761_921, 1_092_616_193, 1_091_043_329)
    weights = (169_678_442, 404_016_070, 532_982_054, 226_879_808, 143_524_631, 365_792_575)
    cross = [((-radix*w+q//2) % q - q//2)*w for q,w in zip(fields, weights, strict=True)]
    correction = pack("<6q", *cross)
    low, bias = pack("<Q", 1 << 31), pack("<Q", 24_888)
    result = {}
    for arm, carry in (("K", b""), ("B", correction)):
        result[arm+".middle"] = low+pack("<Q", (1 << 31)-1)
        result[arm+".forward"] = result[arm+".inverse"] = low
        for factor in ("1", "3"):
            result[arm+".exit"+factor] = carry
            result[arm+".pipeline"+factor] = bias+carry+low
    return result


def sections(image):
    """Extract text and per-function constants with their actual ELF owners."""
    require(len(image) >= 64 and image[:7] == b"\x7fELF\x02\x01\x01" and
            unpack_from("<H", image, 18)[0] == 190 and image[49] == 75, "expected sm_75 CUDA ELF")
    offset, = unpack_from("<Q", image, 40)
    stride, count, index = unpack_from("<HHH", image, 58)
    require(stride == 64 and 0 < index < count and offset+stride*count <= len(image),
            "invalid ELF section table")
    entries = [unpack_from("<IIQQQQIIQQ", image, offset+i*stride) for i in range(count)]

    def data(i, kind=1):
        start, size = entries[i][4:6]
        require(entries[i][1] == kind and size and start+size <= len(image), "invalid ELF section")
        return image[start:start+size]

    names = data(index, 3)
    labels = {}
    for i, entry in enumerate(entries):
        start = entry[0]
        end = names.find(b"\0", start)
        require(end >= start, "invalid ELF name")
        name = names[start:end].decode("ascii")
        if name == ".nv.constant3" or name.startswith((".text.", ".nv.constant2.")):
            require(name not in labels, "duplicate section "+name)
            labels[name] = i
    functions = {}
    for label, i in labels.items():
        if not label.startswith(".text."):
            continue
        symbol = label[6:]
        owner = labels.get(".nv.constant2."+symbol)
        if owner is not None:
            require(entries[owner][7] == i, "invalid constant owner for "+symbol)
        text = data(i)
        require(len(text) % 16 == 0, "truncated kernel "+symbol)
        functions[symbol] = dict(digest=sha256(text).hexdigest(), registers=entries[i][7] >> 24,
                                 constants=data(owner).hex() if owner is not None else "")
    dispatch = data(labels[".nv.constant3"]) if ".nv.constant3" in labels else b""
    return functions, dispatch


def collect(images):
    """Record the owner of each timed section. Ignore CUDA support images."""
    kernels, tables = {}, {}
    for image in images:
        functions, dispatch = sections(image)
        module = sha256(image).hexdigest()
        for symbol, details in functions.items():
            for key, stem in PREFIXES.items():
                if not symbol.startswith(stem):
                    continue
                require(key not in kernels, "duplicate timed function "+key)
                kernels[key] = dict(details, module=module, symbol=symbol)
                if ".pipeline" in key:
                    require(len(dispatch) == 48_640, "invalid dispatch size")
                    tables[module] = sha256(dispatch).hexdigest()
    return kernels, tables


def resources(kernel, role, build, usage):
    """Match ELF register counts to ptxas and cuobjdump for each timed path."""
    name = re.escape(kernel["symbol"])
    registers = kernel["registers"]
    pipeline = role.startswith("pipeline")
    if pipeline:
        maximum, shared = 64, 0  # A further 65,536 dynamic bytes on 1,024 threads.
    elif role.startswith("exit"):
        maximum, shared = 128, 7168
    elif role == "middle":
        maximum, shared = 80, 17408
    else:
        maximum, shared = 64, 32768
    require(0 < registers <= maximum, "register budget exceeded for "+role)
    begin = rf"Compiling entry function '{name}' for 'sm_75'"
    pattern = (rf"Function properties for {name}\n"
               r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
               rf"[^\n]*Used {registers} registers, used {3 if pipeline else 1} barriers\b([^\n]*)")
    matches = re.findall(pattern, build)
    require(len(re.findall(begin, build)) == len(matches) == 1, "unexpected ptxas entry for "+role)
    smem = re.findall(r"(\d+) bytes smem\b", matches[0]) or ["0"]
    cmem = re.findall(r"(\d+) bytes cmem\[2\]", matches[0]) or ["0"]
    require(smem == [str(shared)] and cmem == [str(len(kernel["constants"])//2)],
            "ptxas memory mismatch for "+role)
    signature = rf"Function {name}:\s+REG:{registers} STACK:0 SHARED:{shared} LOCAL:0\b"
    require(len(re.findall(signature, usage)) == 1, "cuobjdump resource mismatch for "+role)


def validate(report):
    """Recheck all recorded timing sections and allocation gates on the host."""
    require(report["inputs"] == [484, Z] and "V13.0.88" in report["version"], "wrong timing build")
    require(all(report[key+"_exit"] == 0 for key in ("build", "elf", "resources")),
            "incomplete ELF inspection")
    kernels = report["timing_kernels"]
    require(kernels.keys() == PREFIXES.keys(), "wrong timed kernel inventory")
    expected = constants(4*Z**4)
    owners = {}
    for key, kernel in kernels.items():
        require(kernel["symbol"].startswith(PREFIXES[key]), "wrong symbol for "+key)
        require(re.fullmatch("[0-9a-f]{64}", kernel["digest"]), "invalid instruction digest")
        if key in TEXT:
            require(kernel["digest"] == TEXT[key], "instruction drift in "+key)
        require(kernel["constants"] == expected[key].hex(), "constant drift in "+key)
        arm, role = key.split(".")
        module = kernel["module"]
        require(re.fullmatch("[0-9a-f]{64}", module), "invalid module digest")
        unit = arm if role.startswith("pipeline") else "main"
        require(owners.setdefault(unit, module) == module, "split owner for "+key)
        resources(kernel, role, report["build_stderr"], report["resources"])
    require(len(set(owners.values())) == 3, "expected two isolated dispatch units and common main")
    require(report["timing_dispatch"] == {owners[arm]: DISPATCH for arm in "KB"},
            "wrong dispatch bytes or owner")
    require(len({k["digest"] for k in kernels.values()}) == 14, "duplicate kernel body")
    return kernels


def inspect_device(report, execute):
    """Called in the packaged worker between compilation and the first launch."""
    require("V13.0.88" in report["version"], "unexpected CUDA compiler")
    execute("elf", ["cuobjdump", "--extract-elf", "all", "check"])
    execute("resources", ["cuobjdump", "--dump-resource-usage", "check"])
    images = (path.read_bytes() for path in Path(__file__).resolve().parent.glob("*.cubin"))
    report["timing_kernels"], report["timing_dispatch"] = collect(images)
    validate(report)
