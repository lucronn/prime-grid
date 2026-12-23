"""Verify the parent square using both the production child terminal and integer bounds."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_check import output_limit
from gfn_discovery_rotated_carry import FIXED, VARIABLE, K, LIMIT, R, center, fold, mont
from gfn_family_four_parent import forced_control, panels, port_data, rounded, terms, variant
from gfn_family_four_parent_link import chained


def bounds():
    for deferred in (False, True):
        for q in (*VARIABLE, *FIXED):
            h = q//2
            # The encoded torus product has error <= 1/2 + |x|/(2*R)
            # in units of one encoded word. Decoding rounds the centered
            # residue exactly for any signed 32-bit input.
            assert 3*q < 2*R and (q-1) % 8 == 0
            radius = K//2+2*abs(q-K)
            for j in range(-2,3):
                for x in (max(-LIMIT,j*K-K//2),min(LIMIT-1,j*K+K//2-1)):
                    assert fold(x,q) == x-j*q and abs(x-j*q) <= radius
            p = max(h,radius) if deferred else h
            assert 2*p < LIMIT
            # Every unfinished common term and every completed corrected
            # pair is at most 4p². A diagonal is at most 2p². A row has
            # either four strict terms or three strict and two diagonals.
            raw = 16*p*p
            assert raw+LIMIT*q < 1<<63 and q*(2-q)%R == 1
            reduced = (raw+LIMIT*q)//R
            assert reduced < LIMIT
            if q in VARIABLE:
                correction = (LIMIT*q+2*radius*h)//R
                assert 3*radius < LIMIT and correction+2*radius < LIMIT
            pad = max(2*(K-q), q-K)
            assert q+2*max(pad,(q+3)//4) < LIMIT
            assert output_limit(q) < q
            yield deferred, q, raw, reduced, 3*radius, (LIMIT*q+2*radius*h)//R+2*radius


def witness():
    """Old shared-D formula has a harmless field zero but can overflow signed finish."""
    q, w = 1103626241, 356961072
    h = q//2
    t = w*w%q
    a = [h-3]+[h]*7
    b = [551810845]+[-551811647]*3+[551810845]*4
    d = [center(t*x,q) for x in b]
    direct = a[0]**2+d[0]*b[0]+2*a[4]*d[4]
    wrong = direct
    for i in (1,2,3):
        j = 8-i
        direct += 2*(a[i]*d[j]+d[i]*a[j])
        wrong += 2*(d[i]*(a[j]+b[j])+(a[i]-b[i])*d[j])
    def finish(total):
        correction = ((2-q)*total+LIMIT)%R-LIMIT
        return (total-correction*q)//R
    assert finish(wrong) >= LIMIT and finish(wrong)-finish(direct)==q
    assert finish(direct) == mont(direct,q)
    print("Overflow witness and corrected row",wrong,finish(wrong),direct,finish(direct))


def topology():
    """Check the rank obstruction on pair-local products over small fields."""
    for q in (7,13,17,41):
        for z in range(1,q):
            # Projective line of combinations with diagonal coefficient 1,
            # plus the pure cross form whose determinant is -1.
            lines = [m for m in range(q) if (z*z-m*m)%q==0]
            assert sorted(lines)==sorted([z,q-z])
            # Mixing sites bypasses the restriction by polarizing diagonals.
            if q%4 == 1:
                root = next(r for r in range(q) if (r*r+1)%q==0)
                def norm(a,b):
                    return (a+root*z*b)*(a-root*z*b)
                for a,b,c,d in ((2,3,5,7),(4,1,1,0),(1,2,0,6)):
                    assert (norm(a+c,b+d)-norm(a,b)-norm(c,d)-2*(a*c+z*z*b*d))%q==0
                    assert (a+c)*(b+d)-a*b-c*d == a*d+b*c
    extras = set()
    count = 0
    for row in range(8):
        for group in terms(row,True):
            for pair in group:
                count += 1
                extras.update(x for x in pair if any(op in x for op in ("*","+","-")))
    assert (count,len(extras)) == (108,36)
    print("Strict two-site lower bounds for k missing directions",
          [72+k*(15-k)//2 for k in range(9)])
    print("Terms and distinct extra operands",count,len(extras))


HOST = r"""
#include <array>
#include <cassert>
#include <climits>
#include <cstdio>
#include <memory>
#include <random>
#include "control.cuh"
#include "forced.cuh"
#include "finishonly.cuh"
#include "direct.cuh"
#include "shared.cuh"
#include "deferred.cuh"
using Words = std::array<int32_t,16>;

template<class Bank, class Setup>
std::unique_ptr<Bank> prepare(Setup init, int q) {
    auto bank = std::make_unique<Bank>();
    init(bank.get(),q);
    return bank;
}

int main() {
    constexpr int n = control::deep;
    std::mt19937 rng(2026122345);
    long long rows = 0, aliases = 0;
    int damaged_scale = 0, damaged_direction = 0, damaged_prefix = 0;
    for (auto p : oriented::primes) {
        const int q = int(p);
        const auto reference = prepare<control::Bank>(control::detail::make_roots,q);
        const auto forced_bank = prepare<forced::Bank>(forced::detail::make_roots,q);
        const auto chain = prepare<finishonly::Bank>(finishonly::detail::make_roots,q);
        const auto direct_bank = prepare<direct::Bank>(direct::detail::make_roots,q);
        const auto parent = prepare<shared::Bank>(shared::detail::make_roots,q);
        const auto swapped = prepare<shared::Bank>(shared::detail::wrong_roots,q);
        const auto scaled = prepare<deferred::Bank>(deferred::detail::make_roots,q);
        for (int i=0; i<8; ++i) {
            const auto& old = reference->wings_back[i];
            const auto& trial = scaled->wings_back[i];
            assert((2LL*old.a.value-trial.a.value)%q==0);
            assert((2LL*old.b.value-trial.b.value)%q==0);
        }
        for (int index=0; index<n+32; ++index) {
            const int slot = index%n;
            const int start = n+slot;
            Words input;
            for (int i=0; i<16; ++i) {
                constexpr int edges[] = {INT_MIN, INT_MAX, 0, 1, -1, 1<<29, -(1<<29), 1<<30};
                input[i] = index<n ? int(rng()) : edges[(index+3*i)%8];
            }
            Words ref=input, force=input, direct_words=input, full=input, half=input;
            control::detail::run<false,1,n>(ref.data(),q,reference.get(),start);
            control::detail::terminal(ref.data(),q,reference.get(),start);
            forced::detail::run<false,1,n>(force.data(),q,forced_bank.get(),start);
            forced::detail::terminal(force.data(),q,forced_bank.get(),start);
            assert(force==ref);
            Words reduced=input;
            finishonly::detail::run<false,1,n>(reduced.data(),q,chain.get(),start);
            finishonly::detail::terminal(reduced.data(),q,chain.get(),start);
            assert(reduced==ref);
            direct::detail::terminal(direct_words.data(),q,direct_bank.get(),start);
            shared::detail::terminal(full.data(),q,parent.get(),start);
            deferred::detail::terminal(half.data(),q,scaled.get(),start);
            assert(full==direct_words);
            for (int i=0; i<16; ++i) {
                assert((int64_t(full[i])-ref[i])%q==0);
                assert((2LL*half[i]-ref[i])%q==0);
                aliases += full[i]!=ref[i];
                damaged_scale += (int64_t(half[i])-ref[i])%q!=0;
            }
            if (index<64) {
                Words wrong=input;
                shared::detail::terminal(wrong.data(),q,swapped.get(),start);
                damaged_direction += wrong!=full;
                if (q<=control::last_variable) {
                    // Change the low anchor at index three to an inclusive prefix.
                    Words prefix=input;
                    shared::detail::wrong_prefix(prefix.data(),q,parent.get(),start);
                    damaged_prefix += prefix!=full;
                }
            }
            ++rows;
        }
    }
    assert(damaged_direction==64*11 && damaged_prefix==64*5 && damaged_scale>rows);
    std::printf("Rows, words, aliases, damaged direction, prefix and scale %lld %lld %lld %d %d %d\n",
                rows,16*rows,aliases,damaged_direction,damaged_prefix,damaged_scale);
}
"""


def check(position):
    from gfn_fourth_split import function, TERMINAL

    public = port_data(panels()[position],False)
    variants = {
        "control":public, "forced":forced_control(public), "finishonly":chained(public),
        "direct":variant(public,False),
        "shared":variant(public,True,True), "deferred":variant(public,True,True,True),
    }
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in (rounded.ARITHMETIC,"gfn_dither_ntt.h"):
            (folder/name).write_text(public[name])
        for name,data in variants.items():
            header = data[rounded.LAYOUT].replace("pair_transform",name)
            if name=="shared":
                terminal = function(header,TERMINAL)
                broken = terminal.replace("void terminal(","void wrong_prefix(")
                broken = broken.replace("const S common =", "x[3] = x[4];\n        const S common =")
                assert "x[3] = x[4]" in broken
                header = header.replace(terminal,terminal+"\n"+broken)
                setup = function(header,"inline void make_roots(")
                wrong = setup.replace("void make_roots(","void wrong_roots(")
                assert wrong.count("(i&2) ?")==2
                wrong = wrong.replace("(i&2) ?", "!(i&2) ?")
                header = header.replace(setup,setup+"\n"+wrong)
            (folder/(name+".cuh")).write_text(header)
        exe = folder/"check"
        run(["clang++","-std=c++17","-O2","-Wall","-Wextra","-Werror","-Wno-unused-parameter",
             "-fsanitize=undefined","-fno-sanitize-recover=all","-I",folder,"-x","c++","-","-o",exe],
            input=HOST,text=True,check=True,timeout=25)
        run([exe],check=True,timeout=35)


def connected():
    """Run the exact chained finish on a public 100-million-digit composite."""
    from gfn_family_four_connected import FACTOR, N, checkpoint, staged_columns, tables
    from gfn_family_four_repack import BALANCED

    radix = 4*BALANCED**4
    assert pow(radix,N,FACTOR) == FACTOR-1
    data = chained(port_data(radix,False))
    data.update(tables(radix))
    data["replay.hpp"] = staged_columns(data[rounded.LAYOUT])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name,text in data.items():
            (folder/name).write_text(text)
        checkpoint.host(folder,True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable the signed checks")
    topology()
    witness()
    cases = list(bounds())
    for deferred in (False,True):
        panel = [row for row in cases if row[0]==deferred]
        print("Deferred, raw, reduced, triple and correction caps",deferred,
              max(row[2] for row in panel),max(row[3] for row in panel),
              *(max(row[k] for row in panel if row[1] in VARIABLE) for k in (4,5)))
    for endpoint in ("low","high"):
        check(endpoint)
    connected()
