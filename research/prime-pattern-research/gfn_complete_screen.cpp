// Five host implementations on identical raw progression windows.
#include "gfn_group_seeds.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <tuple>
#include <vector>

namespace {
using namespace grouped;
#include "reference_euler.h"

constexpr U width = 8192, group_count = 8, capacity = 1u << 19;
using Seeds = std::array<Big,group_count>;
struct WideFactor {
    U prime, offset, left, right;
    W low, high;
};

struct Input {
    Plan plan;
    uint16_t small[283076], large[283076];
    WideFactor factors[256];
    inverse_gate::Row rows[2696];
    U params[16];
};
struct Window {
    W start, control, low, high;
};

template<class T>
void read(T& value) {
    assert(std::fread(&value,sizeof(T),1,stdin)==1);
}

void emit(Big x) {
    assert(x < radix);
    assert(std::fwrite(&x,12,1,stdout)==1);
}

Big recovered(W k, const WideFactor* group, const uint16_t* table) {
    Big sum = 0;
    for (U i=0; i<32; ++i) {
        const auto& f = group[i];
        if (!f.prime) continue;
        const U g = table[f.offset+k%f.prime];
        assert(g && g < f.prime);
        sum += g*((Big(f.high) << 64) | f.low);
    }
    assert(sum < (Big(1) << 117));
    const Big h = ((sum+((Big(1) << 25)-1)) >> 25)&(radix-1);
    // Only the bottom 63 bits of k*h contribute after shifting.
    return (h+(Big(k*W(h)) << 24))&(radix-1);
}

// Slots below 386 become right outputs only after all upper levels finish.
U internal(U group, U node) {
    assert(node >= 2 && node < 32);
    return node < 16 ? 16*group+node : 386+16*group+node-16;
}

template<bool Audit>
void wide_join(W k, const Input& data, Keys& keys, Seeds& seeds) {
    const Plan& plan = data.plan;
    Join<true,Audit> row(k);
    auto& cache = row.cache;
    row.initialize_forward(plan);
    for (U g=0; g<group_count; ++g) {
        Big x = recovered(k,data.factors+32*g,data.large);
        assert(x && x < 2*row.position.q);
        if constexpr (Audit) seeds[g] = x;
        cache[inverse+g] = row.squares(Digits(x),23);
    }
    for (U i=0; i<50; ++i)
        cache[inverse+group_count+i] = row.grouped_inverse(k,plan.groups[85+i],data.large);
    cache[half] = row.squares(Digits(Big(1) << 23),17);
    row.output(plan.left,false,keys.data());
    cache[0] = row.position.one;
    for (U g=0; g<group_count; ++g) {
        const auto* factors = data.factors+32*g;
        auto slot = [&](U node) {
            if (node == 1) return inverse+g;
            if (node < 32) return internal(g,node);
            return factors[node-32].left;
        };
        // The root product is unnecessary. Its inverse is already available.
        for (U i=31; i>=2; --i)
            cache[slot(i)] = row.multiply(cache[slot(2*i)],cache[slot(2*i+1)]);
        for (U i=1; i<16; ++i) {
            const Digits parent = cache[slot(i)];
            const U a = slot(2*i), b = slot(2*i+1);
            const Digits left = cache[a], right = cache[b];
            cache[a] = row.multiply(parent,right);
            cache[b] = row.multiply(parent,left);
        }
    }
    // All leaf parents now live above slot 385.
    for (U i=0; i<254; ++i) {
        const U parent = internal(i/32,16+(i%32)/2);
        cache[data.factors[i].right] = row.multiply(cache[parent],cache[data.factors[i^1].left]);
    }
    for (U i=0; i<50; ++i)
        cache[plan.groups[85+i].factors[0].right] = cache[inverse+group_count+i];
    cache[plan.two] = cache[half];
    cache[scale16] = row.squares(cache[half],2);
    for (const auto& mark : plan.marks)
        cache[mark.output] = row.multiply(cache[mark.input],cache[scale16]);
    row.output(plan.right,true,keys.data()+axes);
    assert(row.calls == 13905);
}

template<bool Diagonal, bool Audit>
void ordinary(W k, const Plan& plan, Keys& keys) {
    Join<Diagonal,Audit> row(k);
    const auto& pos = row.position;
    for (bool right : {false,true}) {
        const Axis& axis = right ? plan.right : plan.left;
        for (U i=1; i<=axis.seeds; ++i) {
            const U code = axis.code[i];
            Digits& seed = row.cache[right ? i : forward+i];
            if constexpr (Diagonal) {
                Big x = right ? pos.reciprocal(k,code&65535) : code;
                if (code >> 31) x = (x+pos.q*((0u-U(x))&15)) >> 4;
                seed = row.squares(row.multiply(Digits(x),pos.scale),23);
            } else {
                seed = pos.seed(k,code,right);
                row.calls += 24;
            }
        }
        row.output(axis,right,keys.data()+(right ? axes : 0));
    }
    assert(row.calls == 21746);
}

using Hit = std::tuple<W,U,U>;
struct Results {
    std::array<U,width/32> struck{};
    std::vector<W> passes;
    std::vector<Hit> hits;
    W walked = 0, checks = 0, count = 0;

    bool operator==(const Results& other) const {
        return struck == other.struck && passes == other.passes && hits == other.hits
            && walked == other.walked && checks == other.checks && count == other.count;
    }
};

template<bool Plant=false>
bool probe(W k, const Input& data, const Keys& keys, Results& out,
           Big injection=0, U limit=capacity) {
    constexpr U end = 4095;
    const Position pos(k);
    const Index index(k,data.params);
    std::array<U,2048> heads;
    heads.fill(end);
    U links[axes];
    for (U j=0; j<axes; ++j) {
        const U tag = index.tag(keys[axes+j]);
        U& head = heads[tag&2047];
        links[j] = ((tag >> 11) << 12) | head;
        head = j;
    }
    for (U i=0; i<axes; ++i) {
        Big x = data.plan.left.value[i];
        U tag = index.tag(keys[i]);
        if constexpr (Plant) {
            if (i < 2) x = i == 0 ? injection : pos.q-injection;
            if (i < 3) tag = index.tag(pos.power(injection));
        }
        U j = heads[tag&2047];
        while (j != end) {
            assert(j < axes);
            const U link = links[j];
            ++out.walked;
            if (link >> 12 == tag >> 11) {
                ++out.checks;
                const Big y = data.plan.right.value[j];
                const Digits power = Plant && i < 2 ? pos.multiply(pos.power(x),pos.power(y << 4))
                                                     : pos.power((x*y) << 4);
                if (power.value() == pos.q-pos.one.value()) {
                    if (out.count < limit) out.hits.emplace_back(k,i,j);
                    ++out.count;
                }
            }
            assert((link&end) == end || (link&end) < j);
            j = link&end;
        }
    }
    if (out.count <= limit) return true;
    out.hits.clear();
    return false;
}

// Compare recorded triples with a full-key sorted join, independent of hash tags.
void check_hits(W k, const Keys& keys, const Results& out, size_t first) {
    std::array<std::pair<Big,U>,axes> index;
    for (U j=0; j<axes; ++j) index[j] = {keys[axes+j].value(),j};
    std::sort(index.begin(),index.end());
    size_t cursor = first;
    for (U i=0; i<axes; ++i) {
        const Big key = keys[i].value();
        auto it = std::upper_bound(index.begin(),index.end(),std::make_pair(key,axes));
        while (it != index.begin() && (it-1)->first == key) {
            --it;
            assert(cursor < out.hits.size() && out.hits[cursor] == Hit(k,i,it->second));
            ++cursor;
        }
    }
    assert(cursor == out.hits.size() && cursor == out.count);
}

void controls(W k, const Input& data, Keys keys, Big x) {
    const Position pos(k);
    keys[0] = pos.power(x);
    keys[1] = pos.power(pos.q-x);
    assert(keys[0].value()==keys[axes].value() && keys[1].value()==keys[0].value());
    assert(keys[2].value()!=keys[0].value());
    Results small, full;
    assert(!probe<true>(k,data,keys,small,x,1) && small.hits.empty());
    assert(probe<true>(k,data,keys,full,x));
    assert(full.count >= 2 && full.checks > full.count && full.count == small.count);
    assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,0,0))==1);
    assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,1,0))==1);
    check_hits(k,keys,full,0);
    emit(full.count);
    emit(full.checks);
}

template<U Arm, bool Audit=false>
Results screen(const Input& data, const Window& window) {
    Results out;
    for (const auto& row : data.rows) {
        for (U j=inverse_gate::first_strike(row,window.start); j<width; j+=row.stride)
            out.struck[j/32] |= 1u << (j%32);
    }
    for (U i=0; i<width; ++i) {
        if (out.struck[i/32] >> (i%32) & 1) continue;
        const W k = window.start+i;
        const bool pass = Arm==0 || Arm==2 ? reference_euler(k) : inverse_gate::passes(k);
        if constexpr (Audit) assert(pass == reference_euler(k));
        if (pass) out.passes.push_back(k);
    }
    if constexpr (Audit) {
        assert(!out.passes.empty() && out.passes.front()==window.control);
        assert(std::fwrite(out.struck.data(),sizeof(U),out.struck.size(),stdout)==out.struck.size());
        emit(out.passes.size());
        assert(std::fwrite(out.passes.data(),sizeof(W),out.passes.size(),stdout)==out.passes.size());
    }
    for (W k : out.passes) {
        Keys keys;
        Seeds seeds;
        if constexpr (Arm < 2) ordinary<Arm==1,Audit>(k,data.plan,keys);
        else if constexpr (Arm < 4) generate<Arm==3,Audit>(k,data.plan,data.small,keys);
        else wide_join<Audit>(k,data,keys,seeds);
        const size_t first = out.hits.size();
        assert(probe(k,data,keys,out));
        if constexpr (Audit) {
            Keys other;
            auto check = [&] { assert(std::memcmp(keys.data(),other.data(),sizeof(Keys))==0); };
            ordinary<false,true>(k,data.plan,other);
            check();
            ordinary<true,true>(k,data.plan,other);
            check();
            generate<false>(k,data.plan,data.small,other);
            check();
            generate<true>(k,data.plan,data.small,other);
            check();
            check_hits(k,keys,out,first);
            for (Big seed : seeds) emit(seed);
            if (k==out.passes.front() || k==out.passes.back())
                for (Digits key : keys) emit(key.value());
            if (k==window.control) controls(k,data,keys,(Big(window.high) << 64) | window.low);
        }
    }
    if constexpr (Audit) {
        emit(out.walked);
        emit(out.checks);
        emit(out.count);
        for (const auto& [k,i,j] : out.hits) {
            emit(k);
            emit(i);
            emit(j);
        }
    }
    return out;
}

void benchmark(const Input& data, const Window (&windows)[3], bool replicate) {
    using Clock = std::chrono::steady_clock;
    using Run = Results (*)(const Input&,const Window&);
    const Run runs[] = {screen<0>,screen<1>,screen<2>,screen<3>,screen<4>};
    Results reference[3];
    std::array<int,3> order{0,3,4};
    const int initial[] = {0,1,4,2,3};
    for (int round=-1; round<(replicate ? 6 : 5); ++round) {
        for (int slot=0; slot<(replicate ? 3 : 5); ++slot) {
            const int arm = replicate ? order[slot] : (initial[slot]+std::max(round,0))%5;
            for (int w=0; w<3; ++w) {
                const auto start = Clock::now();
                Results actual = runs[arm](data,windows[w]);
                const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
                if (round < 0 && arm==0) reference[w] = actual;
                assert(actual == reference[w]);
                if (round >= 0) std::printf("%d %d %d %.9f\n",round,arm,w,elapsed);
            }
        }
        if (replicate && round >= 0) std::next_permutation(order.begin(),order.end());
    }
}
} // namespace

int main(int argc, char** argv) {
    static_assert(sizeof(Big)==16 && sizeof(WideFactor)==32 && sizeof(Digits)==12);
    Input data;
    Window windows[3];
    read(data.plan);
    read(data.small);
    read(data.large);
    read(data.factors);
    read(data.rows);
    read(data.params);
    read(windows);
    for (const auto& w : windows)
        assert(w.start >= (W(1)<<48) && w.start <= (W(1)<<60)-width);
    if (argc == 2) {
        const bool replicate = std::strcmp(argv[1],"--replicate")==0;
        assert(replicate || std::strcmp(argv[1],"--time")==0);
        assert(std::getchar()==EOF);
        benchmark(data,windows,replicate);
    } else {
        assert(argc==1);
        for (const auto& w : windows) screen<4,true>(data,w);
        W k;
        while (std::fread(&k,sizeof(k),1,stdin)==1) {
            assert(k >= (W(1)<<48) && k < (W(1)<<60));
            for (U g=0; g<group_count; ++g) {
                const Big x = recovered(k,data.factors+32*g,data.large);
                assert(x && x < 2*((Big(k)<<24)+1));
                emit(x);
                Join<true,true> row(k);
                emit(row.squares(Digits(x),23).value());
            }
        }
        assert(std::feof(stdin));
    }
}
