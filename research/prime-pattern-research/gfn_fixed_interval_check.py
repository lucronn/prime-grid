"""Check the exact signed states of the two middles in the packaged timing trial."""

from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory
import json

from gfn_fixed_interval_replay import MANIFESTS, configuration, parser
from gfn_fixed_interval_t4 import LAYOUT, gfn_t4, sustained
from gfn_floor_interval_preflight import ISOLATED
from gfn_warp_quartet import COMPILER


def package(point, folder):
    trial = configuration(point)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    assert len(data) == len(trial.files) == 57
    for name, text in data.items():
        (folder/name).write_text(text)
    result = run([sys.executable, "-I", "-B", "-S", "-c", ISOLATED, Path(trial.driver).stem],
                 text=True, cwd=folder, capture_output=True, check=True, timeout=10)
    assert json.loads(result.stdout) == [trial.identity, list(trial.files), trial.build("g++-13", False),
                                         trial.build("g++-13", True), trial.success, trial.window]
    bits = parser.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
    assert len(bits) == 3197 and bits[29:1613].count("1") == {"one": 784, "four": 796}[point]
    body = data[sustained.SEGMENT]
    ordinary = body[body.index("double ring_slice("):body.index("double fixed_slice(")]
    fixed = body[body.index("double fixed_slice("):]
    assert fixed.count("pair_transform::fixed_detail::middle<<<") == 1
    assert fixed.replace("fixed_slice", "ring_slice").replace(
        "pair_transform::fixed_detail::middle<<<", "kernels::middle<<<").strip() == ordinary.strip()
    return data[LAYOUT], data["gfn_oriented.cuh"]


CHECK = """
#include "gfn_pair_transform.cuh"
#include <array>
#include <cassert>
#include <iostream>
#include <random>

using namespace pair_transform;
namespace old = pair_transform::oct_detail;
namespace fixed = pair_transform::fixed_detail;
using Tile = std::array<std::array<S,16>,256>;

template<int From, int To, bool Forward>
void exchange(Tile& a, Tile& b) {
    old::TileWord left[1024];
    fixed::TileWord right[1088];
    for (int lane=0; lane<256; ++lane) {
        const int mask = !Forward && From==16 ? (lane/16&1)*8 : 0;
        old::store_middle<From>(a[lane].data(),left,lane,mask);
        fixed::store_middle<From>(b[lane].data(),right,lane,mask);
    }
    for (int lane=0; lane<256; ++lane) {
        const int mask = !Forward ? 0 : To==16 ? (lane/16&3)*4 : (lane&2)*4;
        old::load_middle<To>(a[lane].data(),left,lane,mask);
        fixed::load_middle<To>(b[lane].data(),right,lane,mask);
    }
    assert(a==b);
}

template<bool Inverse, int Base>
void layers(Tile& a, Tile& b, S q, const Bank* bank, int row) {
    for (int lane=0; lane<256; ++lane) {
        const int start = Base==512 ? row : row*16+lane/16;
        old::run<Inverse,4,Base>(a[lane].data(),q,bank,start);
        fixed::run<Inverse,4,Base>(b[lane].data(),q,bank,start);
    }
    assert(a==b);
}

int main() {
    std::mt19937 rng(20261221);
    std::vector<Bank> bank(1);
    for (U field : primes) {
        const S q = S(field);
        old::make_roots(bank.data(),field);
        for (int block=0; block<512; ++block) {
            const int row = old::row_start(old::physical_row(block));
            assert(row==fixed::row_start(fixed::physical_row(block)));
            Tile a;
            for (auto& lane : a) {
                for (S& word : lane) word = S(int64_t(rng()%(2*field+1))-q);
                lane[block%16] = block&1 ? q : -q;
            }
            Tile b = a;
            layers<false,512>(a,b,q,bank.data(),row);
            exchange<256,16,true>(a,b);
            layers<false,8192>(a,b,q,bank.data(),row);
            exchange<16,1,true>(a,b);
            for (int lane=0; lane<256; ++lane) {
                const int start = row*256+lane;
                old::run<false,1,131072>(a[lane].data(),q,bank.data(),start);
                fixed::run<false,1,131072>(b[lane].data(),q,bank.data(),start);
                assert(a[lane]==b[lane]);
                old::terminal(a[lane].data(),q,bank.data(),start);
                fixed::terminal(b[lane].data(),q,bank.data(),start);
            }
            assert(a==b);
            exchange<1,16,false>(a,b);
            layers<true,8192>(a,b,q,bank.data(),row);
            exchange<16,256,false>(a,b);
            layers<true,512>(a,b,q,bank.data(),row);
        }
    }
    std::cout << "Bitwise signed comparisons across ten checkpoints " << 10*words << '\\n';
}
"""


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable package and signed checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        headers = [package(point, folder) for point in MANIFESTS]
        assert headers[0] == headers[1]
        run([*COMPILER, "-x", "c++", "-", "-o", "compare"], cwd=folder,
            input=CHECK, text=True, timeout=40, check=True)
        run([folder/"compare"], cwd=folder, timeout=60, check=True)
