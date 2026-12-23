"""Run the connected controller with tagged host memory for both independent paths."""

from subprocess import run

from gfn_discovery_even_connected import BASE, ORDERS, SETUP, parent
from gfn_discovery_even_launch import check as pilot_check
from gfn_discovery_middle_reference import check_header


# A unique tag for each path, arm, depth and checkpoint type catches silent
# cross-feeding even when the represented integers at that depth are equal.
STUB = r"""
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
using U = unsigned;
constexpr int length=1, words=1, rounds=8, warm=28, mixed=1584;
constexpr int bytes=sizeof(U), cudaMemcpyDeviceToDevice=1;
constexpr unsigned bankK=1, bankB=2;
const U* roots=&bankK;
U* work=nullptr;
int round_id=-1, measurements=0, checks=0, slot_id=-1;
char expected_order[]="KBBKKBBKBKKBKBBK";
U a=1, b=2;
uint8_t p=1, q=2, extra=0;
U* start[]={&a,&b};
uint8_t* start_bits[]={&p,&q};
struct Arm { uint8_t* next=&extra; } arms[2];
struct Buffers {
    U* input;
    U* work;
    const U* bank;
    U* draws;
    uint8_t* parity;
    uint8_t* next;
};
namespace folded_segment { using Buffers=::Buffers; }
struct Snapshot {
    U tag=0;
    uint8_t parity=0;
    U* image=&tag;
    uint8_t* bits=&parity;
    void save(const U* src, const uint8_t* bit) {
        *image=*src;
        *bits=*bit;
    }
};
struct Challenger {
    const U* bank=&bankB;
    Snapshot starts[2];
    Challenger() {
        for (int i=0; i<2; ++i) starts[i].tag=starts[i].parity=3+i;
    }
};
struct Reference {
    U values[5]={0,1,2,3,4};
    U* image[5];
    Reference() { for (int i=0; i<5; ++i) image[i]=values+i; }
};
void check(int code) { assert(!code); }
void require(bool test, const char*) { assert(test); }
int cudaMemcpy(void* to, const void* from, size_t n, int) { std::memcpy(to,from,n); return 0; }
int cudaMemset(void* to, int value, size_t n) { std::memset(to,value,n); return 0; }
template<class F> double elapsed(F fn) { fn(); return 1.; }
U live_tag(int r, int arm) { return 10+2*r+arm; }
U cold_tag(int r, int arm) { return 40+2*r+arm; }
U expected_input(int r, int arm) { return r<2 ? 1+r+2*arm : cold_tag(r-2,arm); }
namespace publication {
void generate(U& table) { table=100+(++round_id); }
void upload(U* draws, U table) { *draws=table; }
struct GpuSensor {
    void sample(int r, int slot) {
        assert(r==round_id && measurements==2*r+slot);
        slot_id=slot;
    }
};
struct Trial {
    U table=0, data[4]={};
    uint8_t flags[3]={};
    U *image=data, *cold=data+1, *fresh=data+2, *draws=data+3;
    uint8_t *bits=flags, *coldBits=flags+1, *freshBits=flags+2;
    int refreshes=0;
    void refresh_checked() {
        int arm=expected_order[refreshes++]=='B';
        assert(*image==expected_input(round_id,arm) && *bits==*image);
        *fresh=*freshBits=*image+60;
        *draws=table;
    }
    void publish_checked() {
        assert(*image==live_tag(round_id,expected_order[measurements-1]=='B') && *bits==*image);
    }
    void restore_checked() {
        assert(*cold==~0u && *coldBits==255);
        *cold=*coldBits=cold_tag(round_id,expected_order[measurements-1]=='B');
    }
};
}
template<bool Short>
void time_interval(int r, Buffers& engine, const U* factors) {
    assert(measurements==2*r+slot_id && r==round_id);
    assert(expected_order[measurements++]==(Short ? 'B' : 'K'));
    assert(*engine.bank==(Short ? bankB : bankK) && *engine.draws==100u+r);
    assert(*engine.input==expected_input(r,Short)+60 && *engine.parity==*engine.input);
    assert(*engine.next==255);
    for (int i=0; i<mixed; ++i) {
        int offset=29+r/2*mixed+i;
        assert(factors[i]==(exponent_bits[offset]=='1' ? 3u : 1u));
    }
    *engine.input=*engine.parity=live_tag(r,Short);
}
namespace ordinary_check {
void compare_image(const U* image, const uint8_t* parity, const U* ref) {
    int i=checks++;
    assert(*parity==*image);
    if (i<4) {
        assert(*ref==0 && *image==expected_input(i/2,i%2));
    } else {
        int r=(i-4)/4, arm=(i/2)%2;
        assert(*ref==1u+r/2 && *image==(i%2 ? cold_tag(r,arm) : live_tag(r,arm)));
    }
}
}
"""
MAIN = """
int main() {
    Challenger challenger;
    Comparison comparison;
    Reference reference;
    comparison.run(challenger);
    comparison.verify(reference,challenger);
    assert(checks==36 && measurements==16 && comparison.state.refreshes==16 && round_id==7);
}
"""


def check(data, folder):
    original = BASE.payload()
    pilot_check(original)
    # Compare the timed region inside the original host launch recorder to
    # the new one after the sole change of multipliers and interval length.
    unit = original[parent.UNIT]
    start = "    parity_segment::Event first"
    old = unit[unit.index(start):unit.index("    const double after")]
    new = data[SETUP]
    new = new[new.index(start):new.index("    const double after")]
    assert new == old.replace("trial->factors[phase],counts[phase]", "factors,mixed")
    bits = check_header(data[parent.HEADER])
    unit = data[parent.UNIT]
    assert "".join(ORDERS) in STUB
    constants = unit[unit.index("constexpr int intervals"):unit.index("// Reuse")]
    controller = unit[unit.index("struct Comparison {"):unit.index("void experiment()")]
    src = f'constexpr char exponent_bits[]="{bits}";\n'+STUB+constants+controller+MAIN
    binary = folder/"continuations"
    run(["c++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror", "-x", "c++",
         "-", "-o", binary], text=True, input=src, cwd=folder, check=True, timeout=20)
    run([binary], cwd=folder, capture_output=True, check=True, timeout=5)
    print("Tagged host replay passed 16 redraws, 16 calls, 12 individual restarts, 36 checks")
