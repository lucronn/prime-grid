// Serialize each CUDA phase on one host thread and compare with complete keys.
#ifdef NDEBUG
#error Keep assertions enabled for exact checks and binary I/O.
#endif
#include "matched_screen.h"
#include "serial_wave.h"

namespace {
using device::Fixture;
using device::Output;
using device::fourth::Tables;
using device::fourth::Table;
using device::fourth::screen;

static device::Hit records[capacity];

template<class T>
void write_value(const T& value) {
    assert(std::fwrite(&value,sizeof(T),1,stdout)==1);
}

template<bool Packed>
void boundaries(W k, const Tables& data) {
    Table<Packed> table{};
    std::fill_n(table.data+axes,table.count,device::end);
    const Position p(k);
    std::vector<U> inputs;
    for (U shift : {table.head_shift,table.bit_shift}) {
        for (U edge : {0u,1u<<shift,3u<<shift,0u-(1u<<shift)}) {
            for (U i=0; i<32; ++i) {
                const U t = edge+i-16;
                table.insert(t,U(inputs.size()));
                inputs.push_back(t);
            }
        }
    }
    Output build{};
    table.finish(0,&build);
    assert(!build.errors);
    for (U r : inputs) {
        U count = 0;
        for (U t : inputs) {
            const U stored = (t>>table.drop)<<table.drop;
            count += r-stored<=table.span;
        }
        Output out{};
        table.probe(p,data.plan,{},k,0,r,&out,records);
        assert(!out.errors && out.confirmations==count);
    }

    // Both an invalid index and a cycle must cause the caller to reject.
    for (U bad : {axes,0u}) {
        Output out{};
        table.data[axes] = bad;
        table.data[axes+1024] = 1;
        table.data[0] = 0;
        // Probe only bucket zero. Wrapped probes also visit the final
        // bucket, whose original chain can share the damaged link zero.
        table.probe(p,data.plan,{},k,0,table.span,&out,records);
        assert(out.errors==1);
    }
}

template<bool Packed>
void plants(const Tables& data, const Window& w, const Keys& reference) {
    Fixture fixture{w.control,w.low,U(w.high)};
    Keys keys;
    Output out{};
    screen<Packed,false>(&w.control,&data,&out,records,fixture,keys.data());
    assert(!out.errors && out.hits==2 && out.confirmations>=3);
    assert(std::memcmp(keys.data(),reference.data(),sizeof(Keys))==0);
    U positives = 0;
    for (U i=0; i<out.hits; ++i) {
        const auto hit = records[i];
        assert(hit.k==w.control && hit.x<2 && !hit.y);
        positives |= 1u<<hit.x;
    }
    assert(positives==3);
    Output overflow{capacity-1,0,0};
    screen<Packed,false>(&w.control,&data,&overflow,records,fixture,nullptr);
    assert(!overflow.errors && overflow.hits==capacity+1 && overflow.confirmations==out.confirmations);
}

template<bool Packed, bool Shallow>
W compare(W k, const Tables& data, const Keys& reference, const std::vector<Hit>& hits) {
    Keys keys;
    std::memset(keys.data(),255,sizeof(Keys));
    Output out{};
    screen<Packed,Shallow>(&k,&data,&out,records,{},keys.data());
    assert(!out.errors && out.hits<=capacity && out.hits==hits.size());
    assert(std::memcmp(keys.data(),reference.data(),sizeof(Keys))==0);
    std::vector<Hit> reported;
    for (U i=0; i<out.hits; ++i) {
        const auto& h = records[i];
        reported.emplace_back(h.k,h.x,h.y);
    }
    std::sort(reported.begin(),reported.end());
    assert(reported==hits);
    return out.confirmations;
}

template<bool Shallow>
std::array<W,2> verify(W k, const Input& data, const Tables& tables, Results& out,
                       const Window* endpoint=nullptr) {
    Keys reference;
    if constexpr (Shallow) ordinary<false,true>(k,data.plan,reference);
    else generate<true>(k,data.plan,data.small,reference);
    Results full;
    assert(probe(k,data,reference,full));
    check_hits(k,reference,full,0);
    std::sort(full.hits.begin(),full.hits.end());
    const W packed = compare<true,Shallow>(k,tables,reference,full.hits);
    const W direct = compare<false,Shallow>(k,tables,reference,full.hits);
    if (endpoint) {
        for (auto key : reference) emit(key.value());
        if (!Shallow && k==endpoint->control) {
            plants<true>(tables,*endpoint,reference);
            plants<false>(tables,*endpoint,reference);
        }
    }
    out.hits.insert(out.hits.end(),full.hits.begin(),full.hits.end());
    out.count += full.count;
    out.checks += full.checks;
    return {packed,direct};
}

template<bool Shallow>
void panel(const Input& data, const Tables& tables, const Window& w) {
    Results out;
    for (auto row : data.rows)
        for (U i=inverse_gate::first_strike(row,w.start); i<width; i+=row.stride)
            out.struck[i/32] |= 1u<<(i%32);
    for (U i=0; i<width; ++i) {
        if (out.struck[i/32]>>(i%32)&1) continue;
        const W k = w.start+i;
        if (Shallow ? reference_euler(k) : inverse_gate::passes(k)) out.passes.push_back(k);
    }
    assert(!out.passes.empty() && out.passes.front()==w.control);
    write_value(out.struck);
    write_value(U(out.passes.size()));
    for (W k : out.passes) write_value(k);
    W packed = 0, direct = 0;
    for (W k : out.passes) {
        const bool edge = k==w.control || k==out.passes.back();
        const auto totals = verify<Shallow>(k,data,tables,out,edge ? &w : nullptr);
        packed += totals[0];
        direct += totals[1];
    }
    write_value(direct);
    write_value(packed);
    write_value(out.count);
    write_value(out.checks);
    for (auto [k,i,j] : out.hits) {
        write_value(k);
        write_value(i);
        write_value(j);
    }
}
} // namespace

int main() {
    static Input data;
    static Tables tables;
    Window windows[8];
    read(data.plan);
    read(data.small);
    read(data.large);
    read(data.factors);
    read(data.rows);
    read(data.params);
    read(tables);
    read(windows);
    U extra;
    read(extra);
    for (U i=0; i<axes; ++i) {
        assert(data.plan.left.value[i]==tables.plan.values[i]);
        assert(data.plan.right.value[i]==tables.plan.values[axes+i]);
    }
    boundaries<true>(windows[0].control,tables);
    boundaries<false>(windows[0].control,tables);
    for (U i=0; i<6; ++i) panel<false>(data,tables,windows[i]);
    for (U i=6; i<8; ++i) panel<true>(data,tables,windows[i]);
    for (U i=0; i<extra; ++i) {
        W k;
        read(k);
        Results out;
        verify<false>(k,data,tables,out);
    }
    write_value(extra);
    assert(std::getchar()==EOF);
}
