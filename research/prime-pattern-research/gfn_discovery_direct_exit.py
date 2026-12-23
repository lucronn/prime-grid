"""Standalone two-halo carry, physical addresses and matched endpoint prices."""

from array import array
from decimal import Decimal as D
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_aligned_octet_tiles as tiles
import gfn_discovery_direct_host as host
import gfn_discovery_direct_kernel as kernel
from gfn_aligned_octet_tile_price import ENDPOINT, LANES, PLANES, STEP, WORK
from gfn_dither_columns_ptx import CARRY, kernels

UNIT = """
#include <gfn_discovery_direct_exit.cuh>
template __global__ void direct_exit::carry<1>(const unsigned*, const uint16_t*, unsigned*);
template __global__ void direct_exit::carry<3>(const unsigned*, const uint16_t*, unsigned*);
"""

HOST = r"""
#include <cassert>
#include <cstdio>
#include <gfn_discovery_direct_exit.cuh>
using namespace direct_exit;

void physical() {
    U reads = 0, writes = 0, stale = 0;
    for (U block=0; block<blocks; ++block) {
        for (U lane=0; lane<threads; ++lane) {
            const U pos = block*payload+lane-2;
            const U i = pos&(size-1);
            const int ref = (int(block)*254+int(lane)-2+int(size))%int(size);
            assert(i==U(ref));
            for (U j=0; j<fields; ++j) {
                const U addr = Layout<>::source(i)+j*Layout<>::plane;
                const U line = U(ref)/32;
                const U expected = ((line%128*fields+j)*512+line/128)*32+U(ref)%32;
                assert(addr==expected);
                stale += Layout<>::source(i)+j*size!=expected;
                ++reads;
            }
            if (lane>=2 && pos<size) {
                assert(i==writes++);
                assert(((block*payload+lane-3)&(size-1))==(i+size-1)%size);
                assert(((block*payload+lane-4)&(size-1))==(i+size-2)%size);
            }
        }
    }
    assert(reads==23251712 && writes==size && stale==21137920);
    assert(size-(blocks-1)*payload==128);
}

constexpr U n = HOST_LENGTH;
using Grid = Layout<n,HOST_PITCH>;
template<int A>
void replay() {
    U input[n*fields], output[n*fields];
    uint16_t draws[n];
    assert(fread(input,sizeof(U),n*fields,stdin)==n*fields);
    assert(fread(draws,sizeof(uint16_t),n,stdin)==n);
    int changed[3] = {};
    for (U block=0; block*payload<n; ++block) {
        const U start = block*payload;
        First x[threads];
        Projection y[threads];
        Shared state{};
        for (U lane=0; lane<threads; ++lane)
            x[lane] = Grid::load<A>(input,(start+lane-2)%n,state,lane);
        for (U lane=1; lane<threads; ++lane)
            y[lane] = Grid::project<A>(x[lane],draws,(start+lane-2)%n,state,lane);
        for (U lane=2; lane<threads && start+lane-2<n; ++lane)
            Grid::finish<A>(y[lane],output,start+lane-2,state,lane);
        if (block) continue;
        // Undo the f sign, undo the h sign, then suppress the first halo.
        for (int fault=0; fault<3; ++fault) {
            Shared bad = state;
            if (fault==0) {
                const Four a = state.first[1];
                const Two b = state.last[1];
                bad.first[1] = {-a.a,-a.b,-a.c,-a.d};
                bad.last[1] = {-b.e,-b.f};
            }
            if (fault==1) bad.h[1] = -bad.h[1];
            if (fault==2) {
                bad.first[0] = {};
                bad.last[0] = {};
                Grid::project<A>(x[1],draws,n-1,bad,1);
            }
            auto z = Grid::project<A>(x[2],draws,0,bad,2);
            U damaged[n*fields];
            Grid::finish<A>(z,damaged,0,bad,2);
            for (U j=0; j<fields; ++j) changed[fault] += damaged[j*n]!=output[j*n];
        }
    }
    assert(fwrite(output,sizeof(U),n*fields,stdout)==n*fields);
    assert(fwrite(changed,sizeof(int),3,stdout)==3);
}

int main() {
    physical();
    replay<1>();
    replay<3>();
    assert(getchar()==EOF);
}
"""


def replay(folder, plans, arm):
    binary = folder/"exit"
    source = HOST.replace("HOST_LENGTH", str(host.LENGTH)).replace("HOST_PITCH", str(host.PITCH))
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", kernel.ROOT,
         "-x", "c++", "-", "-o", binary], input=source, text=True, timeout=20, check=True)
    packets, cases = zip(*(host.fixture(p, arm) for p in plans), strict=True)
    result = run([binary], input=b"".join(packets), capture_output=True, timeout=10)
    if result.returncode:
        raise RuntimeError(result.stderr.decode())
    output = memoryview(result.stdout).cast("i")
    stride = 11*host.LENGTH+3
    assert len(output) == 2*stride
    for trial, (p, case) in enumerate(zip(plans, cases, strict=True)):
        natural = output[trial*stride:(trial+1)*stride]
        # The independent modular replay consumes tiled input. Reindex the
        # physically separate natural output before using its integer check.
        tiled = array("i", natural)
        for i in range(host.LENGTH):
            for j in range(11):
                tiled[host.offset(i)+j*host.PLANE] = natural[j*host.LENGTH+i]
        faults = host.verify(p, arm, tiled, *case)
        assert min(faults) > 0
        print(arm, p.a, "positions, changed digit-zero words for f, h, halo", host.LENGTH, *faults)


def profile(folder, layout, *, ordinary=None):
    panel = tiles.counts(folder, layout)
    if ordinary is not None:
        (folder/tiles.KERNEL).write_text(ordinary)
    for name, ops in kernels(folder, CARRY if ordinary is not None else UNIT):
        a = int(name.split("Li")[1][0])
        assert ops["bar.sync"] == 2 and ops["st.global.b32"] == 11, ops
        if ordinary is None:
            for op in ("ld", "st"):
                assert ops[op+".shared.v4.b32"] == ops[op+".shared.v2.b32"] == 1, ops
                assert ops[op+".shared.b32"] == 1, ops
        panel[a] = ops
    assert panel.keys() == {"forward", "inverse", "middle", 1, 3}
    return {role: sum(ops.values()) for role, ops in panel.items()}


def prices(results):
    natural, tiled = results["ordinary"], results["tiled"]
    assert tiled["forward"]-natural["forward"] == 6
    assert tiled["inverse"]-natural["inverse"] == 3
    assert all(tiled[a]-natural[a] == 8 for a in (1, 3))
    print("Current endpoint debit per slice us", round(ENDPOINT, 9))
    for arm in ("direct", "shift"):
        new = results[arm]
        assert new["middle"] == tiled["middle"] and new["forward"] == tiled["forward"]
        inverse_debit = (new["inverse"]-tiled["inverse"])*PLANES
        print(arm, "added inverse us, conservative debit", round(STEP*inverse_debit/WORK, 9),
              round(ENDPOINT+STEP*inverse_debit/WORK, 9))
        for a in (1, 3):
            delta = inverse_debit+(new[a]-tiled[a])*LANES
            assert delta < 0
            absolute = (new["forward"]+new["inverse"]-1039-1022)*PLANES+(new[a]-770)*LANES
            residual = STEP*(absolute-delta-(natural[a]-770)*LANES)/WORK-ENDPOINT
            assert abs(residual) < D("1e-20")
            print(arm, a, "us vs ordinary tiled, net vs 770 control, vs paid adjustment",
                  *(round(x, 9) for x in (STEP*delta/WORK, STEP*absolute/WORK,
                                          STEP*absolute/WORK-ENDPOINT)))


def study():
    panels = []
    layout = tiles.source(False)
    tiled = tiles.tile_transform(layout)
    old = tiles.vector_transfer(tiles.generate("forward"), True, source_count=6)
    for s in kernel.CASES:
        print("Survivor endpoint", s)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            kernel.setup(folder, s)
            panel = {"ordinary": profile(folder, layout, ordinary=old),
                     "tiled": profile(folder, tiled, ordinary=tiles.tile_exit(old))}
            for arm in ("direct", "shift"):
                plans = kernel.configure(folder, s, tiled, arm)
                source = (folder/kernel.dispatch.wide.LAYOUT).read_text()
                panel[arm] = profile(folder, source)
                replay(folder, plans, arm)
            for key, counts in panel.items():
                print(key, counts)
            panels.append(panel)
    assert all(panels[0][arm] == panels[1][arm] for arm in ("ordinary", "tiled"))
    # Price the larger count across the two endpoints separately by role.
    prices({arm: {role: max(p[arm][role] for p in panels) for role in counts}
            for arm, counts in panels[0].items()})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable endpoint checks")
    study()
