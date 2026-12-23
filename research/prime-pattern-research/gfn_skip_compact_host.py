"""Match compact roots, sectors and register words against the original lane lookups."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_skip_compact import LAYOUTS, PAIRS, dimensions
from gfn_skip_stripe import CHECK


# Read the C++'s actual offsets, including direction sharing, and compare every
# stored component to the unpacked roots. Every warp must fit inside one sector.
VERIFY = r"""
    const auto* row = bank.stripe+stripe_row<Base>(j);
    const Root expected[] = {
        bank.first[0],
        layer_roots<Inverse,Base,0>(&bank,start).group[0],
        EXPECTED
    };
    constexpr int pairs[8][2] = {PAIRS};
    for (int p=0; p<8; ++p) {
        const auto* address = row+stripe_offset<Inverse,Base>(p);
        assert(address>=bank.stripe && address<bank.stripe+std::size(bank.stripe));
        const int index = int(address-bank.stripe);
        assert((index&1)==(j&1));
        const int even = stripe_row<Base>(j&~1)+stripe_offset<Inverse,Base>(p);
        assert(index/2 == even/2);
        seen[Inverse][index/2] = true;
        const RootTwin target = {expected[pairs[p][0]],expected[pairs[p][1]]};
        assert(std::memcmp(address,&target,sizeof(target)) == 0);
    }"""


def host(folder):
    arm = folder.name.split("_")[0].split("-")
    layout, = [key for key in arm if key in LAYOUTS]
    planes, size, gap = dimensions(layout)
    start = 278880-gap-size
    assert start % 128 == 0
    per_direction = 256 if layout == "aligned" else 136
    check = _replace(CHECK, "offsetof(Bank,stripe) == 262496", f"offsetof(Bank,stripe) == {start}")
    check = _replace(check, "using namespace pair_transform;", f"""using namespace pair_transform;
static_assert(sizeof(Bank::stripe)=={size});
static bool seen[2][{size//32}];""")
    items = [f"layer_roots<Inverse,Base,{d}>(&bank,start).group[{i}]" for d in range(1, 4)
             for i in range(1<<d)]
    pairs = ",".join(f"{{{a},{b}}}" for a, b in PAIRS)
    verify = VERIFY.replace("EXPECTED", ",\n        ".join(items)).replace("PAIRS", pairs)
    check = _replace(check, "    const RootTwin* row = bank.stripe[int(Inverse)]+(Base == 32 ? 256 : 0)+j;", verify)
    check = _replace(check, "    assert(total == 720896);", f"""    assert(total == 720896);
    int common = 0, directions[2] = {{}};
    for (int sector=0; sector<{size//32}; ++sector) {{
        const bool a = seen[0][sector], b = seen[1][sector];
        assert(a || b);
        directions[0] += a;
        directions[1] += b;
        common += a && b;
    }}
    assert(directions[0] == {per_direction} && directions[1] == {per_direction});
    assert(common == {2*per_direction-size//32});""")
    with TemporaryDirectory() as tmp:
        source = Path(tmp)/"check.cpp"
        source.write_text(check)
        binary = source.with_suffix("")
        subprocess.run(["clang++", "-std=c++20", "-O1", "-fsanitize=undefined",
                        "-fno-sanitize-recover=undefined", "-I", folder, source, "-o", binary], check=True)
        subprocess.run([binary], check=True)
    print(folder.name, "planes", planes, "start, bytes, sectors, lines, shared sectors",
          start, size, size//32, (size+127)//128, 2*per_direction-size//32)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable layout checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folders", type=Path, nargs="+")
    for folder in cli.parse_args().folders:
        host(folder)
