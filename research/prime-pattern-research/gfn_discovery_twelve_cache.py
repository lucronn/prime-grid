"""Sector traffic sensitivity for split carries, using the in-place K addresses."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_twelve as trial
from gfn_discovery_direct_kernel import table
from gfn_discovery_parity_retime import cache, seam
from gfn_discovery_shift_order import half_field, words
from gfn_five_sources import _replace


def schedule(epochs, split):
    """Transmit the actual decoded jobs in execution order, row by row."""
    if split:
        trial.verify(epochs)
    lines = [str(len(epochs))]
    for row in epochs:
        inv, fwd = [], []
        carries = [-1]*trial.ROWS
        for b, word in enumerate(row):
            j = half_field(word & trial.COLUMN_MASK)
            if j is not None:
                (inv if word & 3 == 2 else fwd).append(j)
            if split:
                for _, r, t in trial.carry_rows(word, b):
                    carries[r] = t
            elif word >> 24 != 255:
                assert b >= 8
                first = 16*(b-8)
                carries[first:first+16] = [word >> 24]*16
        lines.append(" ".join(map(str, [len(inv), len(fwd), *inv, *fwd, *carries])))
    return "\n".join(lines)+"\n"


DRIVER = r"""
struct Wave {
    std::vector<int> inv, fwd;
    std::array<int,rows> tile;
};

int read_integer() {
    int n;
    if (std::scanf("%d",&n)!=1) throw std::runtime_error("missing schedule entry");
    return n;
}

int traffic(const std::vector<Wave>& waves, bool striped, int capacity, bool parity) {
    Cache cache(capacity);
    const auto input_bit = [&](int position) {
        if (!parity) return;
        cache.touch(bits+position/2,false);
        cache.touch(bits+rows*tiles/2+position/2,false);
    };
    const auto column = [&](const std::vector<int>& jobs, int row, bool write) {
        for (int j : jobs) {
            const int first = 4*((j/2)*rows+row)+2*(j%2);
            cache.touch(first,write);
            cache.touch(first+1,write);
        }
    };
    for (size_t e=0; e<waves.size(); ++e) {
        const auto& wave = waves[e];
        if (e==1) {
            for (int row=0; row<rows; ++row) {
                const int prev = (row+rows-1)%rows;
                for (int f=0; f<fields; ++f)
                    cache.touch(4*(((tiles-1)*fields+f)*rows+prev)+3,false);
                const int last = (prev+1)*tiles-1;
                cache.touch(draw_base+2*last+1,false);
                input_bit(last);
            }
        }
        visit_epoch(striped ? Order::striped : Order::phase,3,
                    [&](int role, int row, bool write) {
            if (role!=1) return column(role ? wave.fwd : wave.inv,row,write);
            const int t = wave.tile[row];
            if (t<0) return;
            for (int f=0; f<fields; ++f) {
                const int first = 4*((t*fields+f)*rows+row);
                for (int s=0; s<4; ++s) cache.touch(first+s,write);
            }
            const int pos = row*tiles+t;
            if (!write) {
                cache.touch(draw_base+2*pos,false);
                cache.touch(draw_base+2*pos+1,false);
                input_bit(pos);
            } else if (parity) {
                cache.touch(bits+rows*tiles+pos,true);
            }
        });
    }
    const auto result = cache.drained();
    const int extra = parity ? (3*tiles+2)*rows : 0;
    assert(result.requests==6*image+2*rows*tiles+rows*(fields+1)+extra);
    return result.fills+result.drains;
}
} // namespace

int main() {
    for (int n=0; n<3; ++n) {
        std::vector<Wave> waves(read_integer());
        for (auto& wave : waves) {
            wave.inv.resize(read_integer());
            wave.fwd.resize(read_integer());
            for (auto& j : wave.inv) j = read_integer();
            for (auto& j : wave.fwd) j = read_integer();
            for (auto& t : wave.tile) t = read_integer();
        }
        for (bool parity : {false,true}) {
            for (bool striped : {false,true})
                for (int half : {6,7,8})
                    std::printf("%d ",traffic(waves,striped,half*mib/2,parity));
            std::puts("");
        }
    }
}
"""


def study(folder):
    body = Path(__file__).with_name("gfn_warp_ring.cpp").read_text().split("struct Boundary {")[0]
    body = _replace(body, "constexpr int addresses = draw_base+tiles*rows*2;",
                    "constexpr int bits = draw_base+tiles*rows*2;\nconstexpr int addresses = bits+2*rows*tiles;")
    binary = folder/"cache"
    run(["clang++", "-std=c++17", "-O3", "-x", "c++", "-", "-o", binary],
        input=body+DRIVER, text=True, check=True, timeout=45)
    jobs = schedule(words(table()), False)
    jobs += schedule(trial.epochs(False), True)+schedule(trial.epochs(), True)
    result = run([binary], input=jobs, text=True, capture_output=True, check=True, timeout=120)
    panels = [list(map(int, line.split())) for line in result.stdout.splitlines()]
    assert len(panels) == 6 and all(len(row) == 6 for row in panels)
    assert panels[0] == cache(seam.move(seam.work.make_plan(10, True)[0]))
    print("K and differences in 32-byte sectors, phase then striped at 3, 3.5, 4 MiB")
    for parity in (0, 1):
        base = panels[parity]
        print("Parity", parity, "K", base)
        for name, row in zip(("FIFO", "adjacent"), panels[2+parity::2], strict=True):
            delta = [x-y for x, y in zip(row, base, strict=True)]
            print(name, delta, "microseconds at 320 GB/s", [v/10000 for v in delta])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable traffic checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
