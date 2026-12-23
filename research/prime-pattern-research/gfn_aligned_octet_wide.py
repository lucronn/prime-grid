"""Host comparison of a retimed 40-block signed boundary in one wide image."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_ring import FiveField, ROOT, pack, prepare, ring, survivor_examples
from gfn_five_sources import _replace
from gfn_ring_duplex import LAYOUT, floor, split_columns


def dependencies():
    """Both column wings must cover the same words, with inter-warp ordering."""
    def wing(row_pitch, register_pitch):
        result = {}
        for lane in range(512):
            outer = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
            for i in range(16):
                offset = lane % 16 + (outer // 16)*row_pitch + 32*i*register_pitch
                result[offset] = lane // 32
        return result

    for pitch, stale in ((4096, 32), (32, 4096)):
        outside = wing(pitch, pitch)
        inside = {pitch*r+c: (r % 32)//2 for r in range(512) for c in range(16)}
        assert outside.keys() == inside.keys()
        assert sum(outside[i] != v for i, v in inside.items()) == 4096
        for pitches in ((pitch, stale), (stale, pitch), (stale, stale)):
            assert wing(*pitches).keys() != inside.keys()
    # Factor each 32-word row into (tile, field, row) or (field, row, tile).
    assert len({t*11+f for f in range(11) for t in range(128)}) == 1408
    assert len({f for f in range(11) for t in range(128)}) == 11
    for row in range(512):
        for k in range(2):
            logical = (row*4096-2+k) % (512*4096)
            local = (row*32-2+k) % (512*32)
            assert (logical//4096, logical%4096//32, logical%32) == (local//32, 127, local%32)
    # Only warp 0 writes seed registers. The other fifteen warps depend on it.
    assert all((512+i)//32 >= 16 and (512+i)%512//32 == i//32 for i in range(512))
    assert sum((i//32) != ((2*(i//32)+1)//32) for i in range(512)) == 480


def wide_layout(original, tiled):
    text = split_columns(original)
    pitch = 32 if tiled else 4096
    text = _replace(text, "input_pitch = Inverse ? 4096 : 32;", f"input_pitch = {pitch};")
    text = _replace(text, "output_pitch = Held || !Inverse ? 4096 : 32;", f"output_pitch = {pitch};")
    text = _replace(text, "(outer/16)*(Held ? 4096 : 32)", f"(outer/16)*{pitch}")
    return _replace(text, "lane%16+(lane/16)*4096;", f"lane%16+(lane/16)*{pitch};")


def carry_helpers(tiled):
    """Keep the selected signed bootstrap and packed record exchange."""
    code = pack(ring(1), 1)
    start = code.index("namespace ring {")
    stop = code.index("template<int A>\n__global__ void")
    host = code[start:stop]
    host = _replace(host, "2*column_blocks+rows/warps", "40")
    host = _replace(host, "blocks == 76", "blocks == 40")
    assert host.count("const int lane = threadIdx.x;") == 2
    host = host.replace("const int lane = threadIdx.x;", "const int lane = threadIdx.x%threads;")
    host = _replace(host, "U* work, U* current, const uint16_t* draws", "U* work, const uint16_t* draws")
    begin = host.index("    const bool held =")
    end = host.index("    // Lane 31 sends", begin)
    host = host[:begin]+host[end:]
    if tiled:
        host = _replace(host, "const Slope s = dither_carry::lift<true,A>(work,nullptr,length,index,x);",
                        """const U local = (U(row*width)-2+(lane&1))&(plane-1);
        const U* last = work+(tiles-1)*fields*plane;
        const Slope s = dither_carry::lift<true,A>(last,nullptr,plane,local,x);""")
        load = """    U* current = work+t*fields*plane;
    const Slope s = dither_carry::lift<true,A>(current,nullptr,plane,local,x);
"""
    else:
        host = _replace(host, "    const int local = row*width+col;\n", "")
        load = "    const Slope s = dither_carry::lift<true,A>(work,nullptr,length,index,x);\n"
        host = _replace(host, "previous,current,plane,1,local);", "previous,work,length,1,index);")
    host = _replace(host, "    // Lane 31 sends", load+"    // Lane 31 sends")
    host += f"constexpr bool tiled = {str(tiled).lower()};\n"
    host = host.replace("__device__ __forceinline__", "inline")
    seed = code[code.index("edge_slope = a.carry.hi"):].split("\n            }", 1)[0]
    assert seed.count("threadIdx.x/width") == 2
    seed = seed.replace("threadIdx.x/width", "(threadIdx.x%threads)/width")
    return host+"} // namespace ring\n", seed


def host_source(folder, tiled):
    # Use the existing logical-column and natural-order replay as the reference.
    source = floor.vector.host_source(floor.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    source = _replace(source, "    columns<true>(data,w);", "    // Stop at the middle image.")
    helpers, seed = carry_helpers(tiled)
    (folder/"wide_carry.h").write_text(helpers)
    original = (ROOT/"gfn_ring_duplex_test.h").read_text()
    left, rest = original.split("template<int A>\nvoid paired(")
    right = "template<int A>\nvoid separate("+rest.split("template<int A>\nvoid separate(")[1]
    right = _replace(right, "uint16_t(random());", "uint16_t((random()&65528)+4);")
    right = _replace(right, "draws.front() = 0;", "draws.front() = 4;")
    right = _replace(right, "draws.back() = 65535;", "draws.back() = 65532;")
    right = _replace(right, "    Image expected = work;", """    Image expected(work.size());
    physical_image(work,expected,false);
    work.swap(expected);""")
    right = _replace(right, "paired<A>(work,draws,table);", "wide<A>(work,draws,table);")
    right = _replace(right, "assert(work==expected);", "physical_image(expected,work,true);")
    body = (ROOT/"gfn_aligned_octet_wide.h").read_text()
    body = _replace(body, "COLUMN_REPLAY", left)
    return source+"\n"+_replace(body, "SEED_REGISTERS", seed)+"\n"+right


def check(folder):
    group, denominator = next(survivor_examples())
    plans = [FiveField(group, denominator, a) for a in (1, 3)]
    assert 1000*(1 << (21+2*(31+120))) < 495*plans[0].q
    prepare(folder, plans, True)
    layout = folder/LAYOUT
    original = layout.read_text()
    binary = folder/"wide"
    for tiled in (False, True):
        print("Tile-major", tiled)
        layout.write_text(wide_layout(original, tiled))
        unit = host_source(folder, tiled)
        run([*floor.quartet.COMPILER, "-I", folder, "-I", ROOT, "-x", "c++", "-", "-o", binary],
            cwd=folder, input=unit, text=True, check=True, timeout=45)
        run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    dependencies()
    with TemporaryDirectory() as directory:
        check(Path(directory))
