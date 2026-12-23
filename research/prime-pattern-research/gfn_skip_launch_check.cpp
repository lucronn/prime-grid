// Run the generated timer on tagged words. Each step poisons the consumed
// parity bank so that the next launch must use the just-published bank.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include "gfn_export_schedule.h"

using U = uint32_t;
struct dim3 {
    int x, y;
    dim3(int a, int b) : x(a), y(b) {}
};

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void check(int status) { require(status==0,"launch error"); }
int cudaGetLastError() { return 0; }

std::string trace;
template<class Body>
double elapsed(Body body, int count) {
    trace += '[';
    body();
    trace += ']';
    return count;
}

namespace pair_transform { constexpr int fields = 11; }
namespace skip_transform { struct Bank {}; }
struct Vector {
    skip_transform::Bank* roots;
    const uint16_t* draws;
    U* input;
    U* work;
    uint8_t* parity;
    uint8_t* next;
};

skip_transform::Bank roots;
uint16_t draws;
U input, work, scratch;
constexpr uint8_t poison = 255;
uint8_t banks[2];
int active;

namespace skip_transform::detail {
template<bool Inverse>
void columns(dim3 grid, int threads, U* dst, const U* src, const Bank* table) {
    require(grid.x==256 && grid.y==11 && threads==512,"column geometry");
    require(dst==&work && src==(Inverse ? &work : &input) && table==&roots,"column arguments");
    if (!Inverse) work = input;
    trace += Inverse ? 'I' : 'F';
}
void middle(dim3 grid, int threads, U* dst, const Bank* table) {
    require(grid.x==512 && grid.y==11 && threads==256,"middle geometry");
    require(dst==&work && table==&roots,"middle arguments");
    trace += 'M';
}
}

void step(const uint8_t* parity, uint8_t* next, U multiplier) {
    require(parity==banks+active && next==banks+(active^1),"bank order");
    require(*parity==(work&1) && *next==poison,"poisoned parity");
    work = 31*work + multiplier;
    *next = uint8_t(work&1);
    banks[active] = poison;
    active ^= 1;
    trace += char('0'+multiplier);
}

namespace skip_ring {
constexpr int blocks = 76, threads = 512;
template<int Multiplier> void pipeline() {}
}
int cudaLaunchCooperativeKernel(const void* kernel, int blocks, int threads, void** args,
                                int shared, void* stream) {
    require(blocks==76 && threads==512 && shared==0 && !stream,"ring geometry");
    require(*static_cast<U**>(args[0])==&work && *static_cast<U**>(args[1])==&scratch &&
            *static_cast<skip_transform::Bank**>(args[2])==&roots &&
            *static_cast<const uint16_t**>(args[3])==&draws,"ring arguments");
    const auto one = reinterpret_cast<const void*>(skip_ring::pipeline<1>);
    const auto three = reinterpret_cast<const void*>(skip_ring::pipeline<3>);
    require(kernel==one || kernel==three,"wrong specialization");
    step(*static_cast<uint8_t**>(args[4]),*static_cast<uint8_t**>(args[5]),kernel==one ? 1 : 3);
    return 0;
}

namespace skip_carry {
template<bool Paired>
void launch(const U* src, const uint8_t* parity, const uint16_t* table, U* dst,
            uint8_t* next, U multiplier) {
    require(Paired && src==&work && table==&draws && dst==&input,"exit arguments");
    trace += 'X';
    step(parity,next,multiplier);
    input = work;
}
}
#include "compiled_slices.h"

using Slice = decltype(&skip_slice);
void replay(Slice timer, const std::vector<U>& plan, const std::vector<int>& lengths,
            int first, bool damaged=false) {
    input = 5;
    active = first;
    banks[active] = damaged ? poison : uint8_t(input&1);
    banks[active^1] = poison;
    Vector engine{&roots,&draws,&input,&work,banks+active,banks+(active^1)};
    U value = input;
    int offset = 0;
    trace.clear();
    for (int count : lengths) {
        const U* start = plan.data()+offset;
        require(timer(engine,&scratch,start,count)==count,"timer count");
        std::string expected = "[F";
        for (int i=0; i<count; ++i) {
            expected += i+1==count ? "MIX" : "M";
            expected += char('0'+start[i]);
            value = 31*value + start[i];
        }
        require(trace==expected+"]" && input==value,"step order");
        trace.clear();
        offset += count;
        const int bank = first^(offset&1);
        require(engine.parity==banks+bank && engine.next==banks+(bank^1) &&
                *engine.parity==(value&1) && *engine.next==poison,"exit bank");
    }
    require(offset==int(plan.size()),"incomplete schedule");
}

template<class Test>
void reject(const char* message, Test test) {
    try {
        test();
    } catch (const std::runtime_error& e) {
        require(e.what()==std::string(message),"unexpected failure");
        return;
    }
    throw std::runtime_error("missed control");
}

int main() {
    for (int first : {0,1}) {
        for (int count : {1,2,64,65,66}) {
            std::vector<U> plan(count);
            for (int i=0; i<count; ++i) plan[i] = i%2 ? 1 : 3;
            replay(skip_slice,plan,{count},first);
        }
        for (int phase : {0,1}) {
            std::vector<U> plan;
            for (int index=0; index<4; ++index) {
                const Block block(phase,index);
                plan.insert(plan.end(),block.multiplier,block.multiplier+block.count);
            }
            const int count = phase ? 1537 : 1584;
            require(int(plan.size())==count,"interval length");
            for (int i=0; i<count; ++i)
                require(plan[i]==(!phase && mixed[i]=='1' ? 3u : 1u),"interval multipliers");
            replay(skip_slice,plan,{count},first);
            std::vector<int> slices(24,phase ? 64 : 66);
            if (phase) ++slices.back();
            replay(skip_slice,plan,slices,first);
        }
    }
    reject("bank order", [] { replay(no_ring_swap,{1,3},{2},0); });
    reject("exit bank", [] { replay(no_exit_swap,{3},{1},1); });
    reject("poisoned parity", [] { replay(skip_slice,{1,3},{2},0,true); });
    reject("poisoned parity", [] { replay(skip_slice,{3},{1},1,true); });
    reject("step order", [] { replay(wrong_exit,{1,3},{2},0); });
    reject("empty ring slice", [] { replay(skip_slice,{},{0},0); });
    reject("unsupported ring multiplier", [] { replay(skip_slice,{1,2},{2},0); });
    require(trace.empty(),"bad multipliers reached the timer");
    std::puts("All 18 launch traces and seven negative controls passed");
}
