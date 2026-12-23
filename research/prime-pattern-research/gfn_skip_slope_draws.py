"""Verify independent 14-bit midpoint draws shared by the three signed GFN branches."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import floor
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx

from gfn_five_sources import _replace
from gfn_midpoint_guard import EVENTS, moments, positive_tail
import gfn_pair_boundary as boundary
from gfn_pair_connected import COMPILER
import gfn_pair_envelope as old
from gfn_skip_carry import field_plans
from gfn_skip_interval_t4 import configuration as control
import gfn_skip_slope as compact


QUANTIZE = "            for (auto& u : tables.host) u = uint16_t((u & 65532u) | 2u);"
UPLOAD = "            check(cudaMemcpy(tables.draws,buffer,table_bytes,cudaMemcpyHostToDevice));"


def midpoint_source(source):
    """Keep the full entropy request, quantization and single upload in the draw timer."""
    start = source.index("double draw_table(Tables& tables) {")
    end = source.index("\n}", start)
    body = source[start:end]
    assert body.index("return wall_ms([&] {") < body.index("getrandom(") < body.index(UPLOAD)
    assert QUANTIZE not in source
    return _replace(source, UPLOAD, QUANTIZE+"\n"+UPLOAD)


def distribution():
    words = Counter((u & 65532) | 2 for u in range(old.TABLE))
    assert words == Counter({4*j+2: 4 for j in range(1 << 14)})
    assert min(words) == old.TABLE-max(words) == 2
    # The left endpoint admits an invalid residual at the zero coordinate.
    assert floor(-old.DELTA) == -1 and floor(F(min(words), old.TABLE)-old.DELTA) == 0
    print("Midpoint alphabet, preimages per level, endpoints", len(words), words[2],
          min(words), max(words))


def envelopes():
    """For matching states the same coordinate envelope bounds all three branches."""
    assert (old.N, old.SMALL, old.LARGE, old.TABLE) == (
        compact.N, compact.SMALL, compact.LARGE, compact.TABLE)
    assert EVENTS == 2*old.N*(old.N//2+683)
    old.word_bounds()
    boundary.bounds()
    with field_plans():
        assert boundary.FIELDS == compact.FIELDS
        boundary.bounds()
    compact.word_ranges()
    old_guard = old.GUARD*old.Q
    new_guard = compact.GUARD*compact.Q
    assert old_guard > new_guard
    old_error = old.DELTA + F(64002, old.SMALL)
    new_error = compact.bound(compact.D, 77, 10543)
    assert old_error < new_error < F(2, old.TABLE)
    assert new_error > F(1, old.TABLE)  # The same bound fails at 15 bits.
    print("Floor error bounds, original and compact, half cell",
          float(old_error), float(new_error), 2/old.TABLE)

    # A validated bridge preserves each mathematical digit exactly. At later
    # steps the same residue fixes the inverse coordinate modulo one, even
    # if implementation errors choose different allowed floors at a tie.
    count, fixed, mean, cap, variance = moments(14, False)
    assert count == old.N//2 and fixed == 2
    assert old.N*F(2*old.SMALL+1, old.SMALL**2) < compact.SLACK
    with ctx.workprec(192):
        for label, guard in (("original", old_guard), ("compact", new_guard)):
            for point in ("large", "one", "four"):
                radix = compact.RADICES[point]
                distance = guard/radix**2 - fixed - old.N*mean - compact.SLACK
                power = distance**2/(2*count*variance+2*cap*distance/3)
                lower = F(floor(10000*power), 10000)
                bernstein = EVENTS/old.exponential_lower(lower, 150)
                upper = positive_tail(count, cap, variance, distance)[1]
                assert upper < compact.ball(bernstein) and bernstein < old.SPAN_RISK
                print(label, point, "threshold, Bernstein, positive-part",
                      float(distance), float(bernstein), upper.str(10))


def dependence_controls():
    """Check why marginal uniformity and an observed table are insufficient."""
    n, c = old.N, old.SMALL
    guard = old.GUARD*old.Q
    # For a constant input C/2, repeating one uniform midpoint everywhere
    # makes all refreshed digits have one sign and magnitude >= C/2-1.
    # Coefficient n-1 has no negated summands in the wrapped square.
    assert n*(c//2-1)**2 > guard

    # After seeing draws, choose x_i=floor(C(1-U_i-2/65536)). All refresh
    # floors are zero, even allowing the full strict half-cell error.
    for draw in range(2, old.TABLE, 4):
        digit = c*(old.TABLE-draw-2)//old.TABLE
        assert 0 <= digit < c
        assert 0 <= digit*old.TABLE+(draw-2)*c
        assert digit*old.TABLE+(draw+2)*c <= c*old.TABLE
        if draw < old.TABLE//2:
            assert digit >= c//2
    # Every pair with two draws below the midpoint contributes at least
    # C²/2, counted twice. Disjoint successes have a Bin(n/2,1/4) count.
    last_safe = floor(2*guard/c**2)
    mean = n//8
    variance = F(3*mean, 4)
    assert 0 < last_safe < mean
    failure = 1 - variance/(variance+(mean-last_safe)**2)
    assert failure > F(999996, 1000000)
    print("Repeated draw fails both guards. Adaptive minimum pair count, failure lower bound",
          last_safe+1, float(failure))


# The mock fills the full table with reproducible 16-bit cycles. Each fresh
# call deliberately gets short, odd-byte reads and an interrupted first read.
HOST = r"""
#include <algorithm>
#include <cassert>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace fixture {
constexpr size_t size = 1 << 21;
constexpr size_t table_bytes = size*sizeof(uint16_t);
struct Tables {
    std::vector<uint16_t> host = std::vector<uint16_t>(size);
    std::vector<uint16_t> device = std::vector<uint16_t>(size);
    uint16_t* draws = device.data();
};
enum Failure { clean, empty_read, io_error, upload_error };
Failure fault = clean;
std::vector<uint16_t> entropy(size);
size_t supplied;
int reads, timings, uploads, refreshes;
bool timed = false;
Tables* active;

void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}
void check(int status) { require(status == 0, "upload failed"); }
int cudaGetLastError() { return 0; }
template<class Body> double wall_ms(Body body) {
    assert(!timed);
    timed = true;
    ++timings;
    try {
        body();
    } catch (...) {
        timed = false;
        throw;
    }
    timed = false;
    return 1;
}
long getrandom(uint8_t* dst, size_t requested, int flags) {
    assert(timed && timings == 1 && flags == 0 && requested == table_bytes-supplied);
    assert(dst == reinterpret_cast<uint8_t*>(active->host.data())+supplied);
    if (++reads == 1) { errno = EINTR; return -1; }
    if (supplied && fault == empty_read) return 0;
    if (supplied && fault == io_error) { errno = EIO; return -1; }
    const size_t n = std::min<size_t>(requested, 65537);
    std::memcpy(dst, reinterpret_cast<uint8_t*>(entropy.data())+supplied, n);
    supplied += n;
    return long(n);
}
constexpr int cudaMemcpyHostToDevice = 1;
int cudaMemcpy(uint16_t* dst, const uint8_t* src, size_t n, int direction) {
    assert(timed && timings == 1 && supplied == n && n == table_bytes);
    assert(direction == cudaMemcpyHostToDevice && dst == active->draws);
    assert(src == reinterpret_cast<uint8_t*>(active->host.data()));
    for (size_t i=0; i<size; ++i)
        require(active->host[i] == 4*(entropy[i]/4)+2, "wrong midpoint");
    if (fault == upload_error) return 1;
    std::memcpy(dst,src,n);
    ++uploads;
    return 0;
}
#include "draws.h"

struct Boundary {};
struct Signed { int input = 0, work = 1; };
struct Vector : Signed { int parity = 0, next = 1; };
namespace pair_refresh {
void launch(int in, std::nullptr_t, const uint16_t* table, int out, std::nullptr_t) {
    assert(timed && uploads==1 && table==active->draws && in!=out);
    assert(timings == refreshes+2 && refreshes<2);
    ++refreshes;
}
}
namespace skip_refresh {
void launch(int in, int parity, const uint16_t* table, int out, int next) {
    assert(timed && uploads==1 && table==active->draws);
    assert(in!=out && parity==in && next==out && timings==4 && refreshes==2);
    ++refreshes;
}
}
struct Phase {
    Tables tables;
    Signed octet, paired;
    Vector vector;

    void audit(Boundary&, int, int step) {
        assert(!timed && refreshes==3 && step==-1);
        assert(octet.input==paired.input && paired.input==vector.input);
        assert(vector.input==vector.parity && vector.next!=vector.parity);
    }
    #include "prepare.h"
};

void attempt(Phase& phase, int interval, unsigned generation, Failure error) {
    Boundary b;
    active = &phase.tables;
    for (size_t i=0; i<entropy.size(); ++i) entropy[i] = uint16_t(i+generation*4099u);
    supplied = reads = timings = uploads = refreshes = 0;
    fault = error;
    try {
        phase.prepare(b,interval);
        assert(error==clean && uploads==1 && supplied==table_bytes && reads>2);
        assert(active->host==active->device && refreshes==3);
    } catch (const std::runtime_error& ex) {
        if (error==clean) throw;
        const char* expected = error==upload_error ? "upload failed" : "random table generation failed";
        assert(!std::strcmp(ex.what(),expected));
        assert(uploads==0 && timings==1 && refreshes==0);
    }
}
void test() {
    Phase mixed, plain;
    assert(mixed.tables.draws!=plain.tables.draws);
    attempt(mixed,-1,0,clean);
    const auto prefix = mixed.tables.device;
    attempt(mixed,0,1,clean);
    assert(prefix != mixed.tables.device);
    attempt(plain,1,2,clean);
    const auto first = mixed.tables.device, other = plain.tables.device;
    assert(first != other);
    for (auto error : {empty_read,io_error,upload_error}) {
        attempt(mixed,0,3,error);
        assert(first==mixed.tables.device);
    }
    attempt(mixed,0,4,clean);
    assert(mixed.tables.device!=first && plain.tables.device==other);
}
}
int main() {
    try { fixture::test(); }
    catch(const std::runtime_error& ex) {
        std::fprintf(stderr,"%s\n",ex.what());
        return 1;
    }
}
"""


def paired_sources(point, root):
    data = control(point).payload()
    common = midpoint_source(data["gfn_pair_common.cuh"])
    variants = data["gfn_warp_variants.cuh"]
    if root is not None:
        folder = root/point
        assert (folder/"gfn_pair_common.cuh").read_text() == common
        assert (folder/"gfn_warp_variants.cuh").read_text() == variants
    start = common.index("double draw_table(")
    draw = common[start:common.index("\n}", start)+2]
    start = variants.index("    void prepare(")
    prepare = variants[start:variants.index("    void advance(", start)]
    assert variants.count("draw_table(tables)") == 1
    assert variants.count("tables.draws") == 6
    gates = ("mixed.audit(b,-1,0)", "mixed.prepare(b,-1)", "mixed.audit(b,-1,28)",
             "plain.audit(b,-1,29)", "mixed.prepare(b,0)", "plain.prepare(b,1)",
             "mixed.match_start(b)", "plain.match_start(b)", "soak(mixed,plain,b)")
    indices = [variants.index(gate) for gate in gates]
    assert indices == sorted(indices)
    return draw, prepare


def host_check(root):
    draw, prepare = paired_sources("one", root)
    assert paired_sources("four", root) == (draw, prepare)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"prepare.h").write_text(prepare)
        program = folder/"tables.cpp"
        program.write_text(HOST)
        binary = folder/"tables"
        for label, quantize in (("midpoint", QUANTIZE), ("raw", ""),
                                ("left endpoint", QUANTIZE.replace(" | 2u", ""))):
            (folder/"draws.h").write_text(_replace(draw, QUANTIZE, quantize))
            run([*COMPILER, program, "-o", binary], check=True, timeout=20)
            result = run([binary], text=True, capture_output=True, timeout=10)
            if label == "midpoint":
                assert result.returncode == 0 and not result.stderr, result.stderr
                rows = result.stdout.splitlines()
                assert rows == [f"DRAW {phase}"+" 1.0000000"*4 for phase in (-1, 0, 1, 0)]
            else:
                assert result.returncode == 1 and result.stderr.strip() == "wrong midpoint"
    print("Verified prefix, two phases and fresh retry, three read/upload failures, two wrong alphabets")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable midpoint checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folder", nargs="?", type=Path, help="staged one/ and four/ worker directories")
    args = cli.parse_args()
    distribution()
    envelopes()
    dependence_controls()
    host_check(args.folder)
