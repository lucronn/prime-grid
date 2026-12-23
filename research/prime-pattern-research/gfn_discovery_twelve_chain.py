"""Replay the 143-epoch K boundary at full d=484 width against serial squares."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_kernel import ROOT, kernel, ring
from gfn_discovery_twelve import sources
from gfn_five_sources import _replace


def boundary(tiled):
    tiled = _replace(tiled, "upper(groups)", "upper(blocks)")
    start = tiled.index("            if (role>=blocks)")
    end = tiled.index("            const auto job = decode", start)
    tiled = tiled[:start]+"""            if (role>=blocks) {
                advances += upper[block].step<A>(work,draws,bits,next,block,e,word);
                continue;
            }
"""+tiled[end:]
    return _replace(tiled, "advances==4096);", """advances==rows*tiles);
    int migrations = 0;
    for (int b=0; b<blocks; ++b) {
        for (int r=0; r<row_count(b); ++r) assert(upper[b].progress[r]==tiles);
        migrations += upper[b].migrations;
    }
    assert(migrations==8920);
    std::cout << "Carry jobs and changes of physical warp " << advances << " " << migrations << std::endl;""")


def chain():
    source = (ROOT/"gfn_discovery_parity_chain.cpp").read_text()
    # Send the second carry through the cooperative path too. The original
    # standalone exit remains the independent source of words and parity.
    start = source.index("    edge_columns<true>(work,work,table);")
    end = source.index("    current.swap(next);", start)
    source = source[:start]+"""    fill(draws,uint32_t(20261221948ULL));
    std::fill(next.begin(),next.end(),2);
    std::fill(comparison.begin(),comparison.end(),3);
    standalone<3>(reference,draws,ordinary,current,comparison);
    boundary<3>(work,reference,ordinary,table,draws,current,next);
    assert(comparison==next);
"""+source[end:]
    source = _replace(source, "void witness_wrap(Image& image,",
                      "void witness_wrap(Image& work, const Banks& table, Image& image,")
    source = _replace(source, "witness_wrap(ordinary,", "witness_wrap(work,table,ordinary,")
    source = _replace(source, "    square(inverse);", """    square(inverse);
    edge_columns<false>(work,image,table);
    middle(work,table);""")
    return _replace(source, "        if (draw==1212) {", """        if (draw==1212) {
            Bits scheduled(length,2);
            boundary<1>(work,inverse,image,table,draws,bits,scheduled);
            assert(scheduled==next);""")


def replay(folder):
    data = sources()
    # Stage the standard serial K checker, then install the 384-thread carry
    # with host intercepts at the two device synchronization points.
    stage(folder, {**data, kernel.RING: ring()})
    carry = _replace(data[kernel.RING], 'asm volatile("barrier.sync 2, 384;" ::: "memory");',
                     "++arrivals;")
    carry = _replace(carry, "__syncwarp(0xffffffffu);", "if (publishing) return;")
    (folder/kernel.RING).write_text(carry)
    (folder/"cooperative_host.hpp").write_text(Path(__file__).with_suffix(".h").read_text())
    tiled = folder/"tiled.hpp"
    tiled.write_text(boundary(tiled.read_text()))
    unit = folder/"twelve.cpp"
    unit.write_text(chain())
    compile_staged(folder, source=unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable full-width checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
