// Single-lane replay of the CUDA mask, Euler test and all graph phases.
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include <algorithm>
#include <cstdio>
#include <tuple>

namespace {
using namespace four_wave;

constexpr U capacity = 1u<<19;
static Plan plan;
static Hit records[capacity];
static_assert(sizeof(Digits)==12 && sizeof(Hit)==16 && sizeof(Output)==24);

void require(bool ok) {
    if (!ok) throw std::runtime_error("fourth-power replay mismatch");
}

template<typename T>
void output(const T* items, size_t count) {
    require(std::fwrite(items,sizeof(T),count,stdout)==count);
}

void evaluate(const W* positions, U count, U scale, bool sample) {
    Output result{};
    Digits audit[2*side]{};
    const W chosen = sample ? positions[0] : 0;
    for (blockIdx.x=0; blockIdx.x<count; ++blockIdx.x)
        screen<320>(positions,&plan,scale,&result,records,capacity,chosen,audit);
    require(!result.errors && result.hits<=capacity && result.hits<=result.checks);
    std::sort(records,records+result.hits,[](const Hit& a, const Hit& b) {
        return std::tie(a.t,a.row,a.column)<std::tie(b.t,b.row,b.column);
    });
    output(&result,1);
    if (sample) output(audit,2*side);
    output(records,result.hits);
}

// Validate every offset of a wrapping probe against an independent scan
// and exercise overflow on a genuine archived positive position.
void boundaries(W t) {
    const Position p(4*t);
    Table table{};
    const U values[] = {0,1,2,3,4,11,12,13,0xffffffffu,0xfffffffeu,
                        0x1fffeu,0x20000u,0x3fffffu,0x400000u};
    for (U v : values) {
        std::fill_n(table.head,buckets,end);
        std::fill_n(table.bitmap,buckets,0);
        table.insert(0,v);
        table.insert(1,v);
        for (U delta=0; delta<=17; ++delta) {
            for (U r : {v+delta,v-delta}) {
                Output result{};
                table.probe(p,plan,4,0,r,&result,records,capacity);
                require(!result.errors && result.checks==(r-(v&~3u)<=12 ? 2u : 0u));
            }
        }
    }
    table.link[1] = (table.link[1]&~end) | 1u;
    Output damaged{};
    table.probe(p,plan,4,0,0x400000u,&damaged,records,capacity);
    require(damaged.errors==1);

    blockIdx.x = 0;
    Output overflow{};
    Hit sentinel{0,17,23};
    screen<320>(&t,&plan,4,&overflow,&sentinel,0,0,nullptr);
    require(overflow.hits && overflow.errors==overflow.hits &&
            sentinel.t==0 && sentinel.row==17 && sentinel.column==23);
}
} // namespace

int main() {
    require(std::fread(&plan,sizeof(plan),1,stdin)==1);
    // Only published prime positions at 33..40 bits take the scale-four path.
    W t;
    U n;
    require(std::fread(&n,sizeof(n),1,stdin)==1 && n==4858);
    W previous = 255;
    for (U i=0; i<n; ++i) {
        require(std::fread(&t,sizeof(t),1,stdin)==1 && t>previous && t<65536);
        if (!i) boundaries(t);
        evaluate(&t,1,4,false);
        previous = t;
    }
    // The planted positive has order 2N, while the changed partner
    // has a different N-th power. Both use the high-width conversion.
    W control;
    Big expected, changed;
    require(std::fread(&control,sizeof(control),1,stdin)==1);
    require(std::fread(&expected,sizeof(expected),1,stdin)==1);
    require(std::fread(&changed,sizeof(changed),1,stdin)==1);
    const Position high(4*control);
    const Big factor = 20*fourth(plan.x[0]);
    require(confirm(high,factor,expected) && !confirm(high,factor,changed));
    const auto rows = four_gate::mask_rows();
    W positions[four_gate::width];
    require(std::fread(&n,sizeof(n),1,stdin)==1);
    for (U j=0; j<n; ++j) {
        require(std::fread(&t,sizeof(t),1,stdin)==1);
        four_gate::require_range(t,1);
        blockIdx.x = 0;
        U masked = 0, used = 0;
        four_gate::gate(rows.data(),U(rows.size()),t,&masked,&used,positions,four_gate::width);
        require(used && used<=masked && masked<=four_gate::width);
        std::sort(positions,positions+used);
        output(&masked,1);
        output(&used,1);
        output(positions,used);
        evaluate(positions,used,20,true);
    }
    return std::getchar()==EOF && !std::ferror(stdin) && std::fflush(stdout)==0 ? 0 : 1;
}
