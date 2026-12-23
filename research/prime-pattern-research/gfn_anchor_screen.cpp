// Matched host windows for the original grouped screen and the new anchor grid.
#include <gfn_group_seeds.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <tuple>
#include <vector>

namespace {
using namespace grouped;
constexpr U width = 8192, limit = 1u << 19;
using Rows = std::array<inverse_gate::Row,2696>;

template<class T>
void read(T& data) {
    assert(std::fread(&data,sizeof(data),1,stdin)==1);
}

template<class T>
void read_array(std::vector<T>& data, U n) {
    data.resize(n);
    assert(std::fread(data.data(),sizeof(T),n,stdin)==n);
}

struct Anchor {
    U calls, inverse[27][2], forward[185], fields[35], output[2][axes];
    W bases[11];
    Big values[2][axes];
    std::vector<U> graph[2];
    std::vector<unsigned char> table;

    void load() {
        U bytes, left, right;
        read(calls);
        read(bytes);
        read(left);
        read(right);
        assert(bytes == 1475 && left <= 1024-261 && right <= 1024-261);
        read(inverse);
        read(forward);
        read(fields);
        read_array(graph[0],left);
        read_array(graph[1],right);
        read(output);
        read(bases);
        read_array(table,bytes);
        read(values);
    }
};

struct Input {
    Plan old;
    uint16_t lookup[283076];
    Anchor anchor;
    Rows mask[2];
    U params[16];
};
struct Window {
    W first;
    Big injection[2];
};

template<bool Audit>
Digits squares(const Position& pos, Digits z, U count) {
    for (U i=0; i<count; ++i) {
        z = inverse_gate::square(z,pos.modulus,0);
        if constexpr (Audit) assert(z.value() < 2*pos.q);
    }
    const Big value = z.value();
    return Digits(value >= pos.q ? value-pos.q : value);
}

template<bool Audit>
void build_keys(W k, const Anchor& data, Keys& keys) {
    const Position pos(k,22);
    Digits cache[1024];
    U calls = 0;
    auto start = [&](Big base, U count) {
        assert(base < radix);
        calls += 1+count;
        return squares<Audit>(pos,pos.multiply(Digits(base),pos.scale),count);
    };
    // (2^-64)*R and 2^64 begin the two shortened ladders.
    cache[1] = squares<Audit>(pos,Digits(W(1) << 23),15);
    calls += 15;
    U slot = 2;
    for (auto [p, offset] : data.inverse) {
        const U t = data.table[offset+k%p];
        assert(t && t < p);
        const Big a = (1+t*pos.q)/p;
        if constexpr (Audit) assert(a*p == 1+t*pos.q && a < pos.q);
        cache[slot++] = start(a,21);
    }
    cache[slot++] = start(Big(1) << 64,15);
    for (U p : data.forward) {
        const W fourth = W(p)*p*p*p;
        cache[slot++] = start(Big(fourth)*fourth,18);
    }
    for (W p : data.bases) cache[slot++] = start(Big(p)*p,20);
    auto product = [&](U code) {
        ++calls;
        const U a = code&1023, b = code >> 10;
        if constexpr (Audit) assert(a && b && a < slot && b < slot);
        return pos.multiply(cache[a],cache[b]);
    };
    assert(slot == 226);
    for (U code : data.fields) cache[slot++] = product(code);
    assert(slot == 261);
    for (U side : {1u,0u}) {
        slot = 261;
        for (U code : data.graph[side]) cache[slot++] = product(code);
        U j = side*axes;
        for (U code : data.output[side]) {
            Digits z = product(code);
            if (side && z.value()) z = Digits(pos.q-z.value());
            keys[j++] = z;
        }
    }
    assert(calls == data.calls);
}

template<U Twos>
bool gate(W k) {
    const Big q = (Big(k) << Twos)+1;
    const U length = inverse_gate::width(k)-6;
    const U prefix = 1+U((k-1) >> length);
    Digits x(W(1) << (87-prefix));
    const W suffix = W(0)-k;
    for (int i=int(length)-1; i>=0; --i)
        x = inverse_gate::square(x,Digits(q),U(suffix >> i)&1);
    for (U i=1; i<Twos; ++i) x = inverse_gate::square(x,Digits(q),0);
    const Big z = x.value();
    return (z >= q ? z-q : z) == radix%q;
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

template<bool New, bool Plant>
bool confirm(const Position& pos, const Input& data, U i, U j, Big injection) {
    Big x = New ? data.anchor.values[0][i] : data.old.left.value[i];
    const Big y = New ? data.anchor.values[1][j] : data.old.right.value[j];
    if constexpr (Plant) {
        if (i == 0) x = injection;
        if (i == 1) x = pos.q-injection;
    }
    Digits z;
    if constexpr (New) {
        // The full 159-bit base would overflow Big before reduction.
        const Digits a = pos.multiply(Digits(x%pos.q),pos.scale);
        const Digits b = pos.multiply(Digits((y << 12)%pos.q),pos.scale);
        z = squares<Plant>(pos,pos.multiply(a,b),21);
    } else if constexpr (Plant) {
        z = pos.multiply(pos.power(x),pos.power(y << 4));
    } else {
        z = pos.power((x*y) << 4);
    }
    return z.value() == pos.q-pos.one.value();
}

template<bool New, bool Plant=false>
bool join(W k, const Input& data, const Keys& keys, Results& out,
          Big injection=0, U capacity=limit) {
    constexpr U end = 4095;
    const Position pos(k,New ? 22 : 24);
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
        U tag = index.tag(keys[i]);
        if constexpr (Plant) {
            if (i < 3) tag = index.tag(keys[axes]);
        }
        U j = heads[tag&2047];
        while (j != end) {
            assert(j < axes);
            const U link = links[j];
            ++out.walked;
            if (link >> 12 == tag >> 11) {
                ++out.checks;
                if (confirm<New,Plant>(pos,data,i,j,injection)) {
                    if (out.count < capacity) out.hits.emplace_back(k,i,j);
                    ++out.count;
                }
            }
            assert((link&end) == end || (link&end) < j);
            j = link&end;
        }
    }
    if (out.count <= capacity) return true;
    out.hits.clear();
    return false;
}

void emit(const Keys& keys) {
    for (Digits key : keys) {
        const Big x = key.value();
        assert(x < radix && std::fwrite(&x,12,1,stdout)==1);
    }
}

template<bool New>
U exact_matches(W k, const Input& data, const Keys& keys, const Results& out, size_t cursor) {
    std::array<std::pair<Big,U>,axes> right;
    for (U j=0; j<axes; ++j) right[j] = {keys[axes+j].value(),j};
    std::sort(right.begin(),right.end());
    const Position pos(k,New ? 22 : 24);
    U matched = 0;
    for (U i=0; i<axes; ++i) {
        const Big x = keys[i].value();
        auto it = std::upper_bound(right.begin(),right.end(),std::make_pair(x,axes));
        while (it != right.begin() && (it-1)->first == x) {
            ++matched;
            const U j = (--it)->second;
            if (confirm<New,false>(pos,data,i,j,0)) {
                assert(cursor < out.hits.size() && out.hits[cursor] == Hit(k,i,j));
                ++cursor;
            }
        }
    }
    assert(cursor == out.hits.size() && cursor == out.count);
    return matched;
}

template<bool New, bool Audit=false>
Results screen(const Input& data, const Window& w) {
    Results out;
    for (const auto& row : data.mask[New])
        for (U j=inverse_gate::first_strike(row,w.first); j<width; j+=row.stride)
            out.struck[j/32] |= 1u << (j%32);
    for (U i=0; i<width; ++i) {
        if ((out.struck[i/32] >> (i%32))&1) continue;
        const W k = w.first+i;
        if (gate<New ? 22 : 24>(k)) out.passes.push_back(k);
    }
    if constexpr (Audit) {
        assert(!out.passes.empty());
        assert(std::fwrite(out.struck.data(),1,width/8,stdout)==width/8);
        const size_t n = out.passes.size();
        assert(std::fwrite(out.passes.data(),sizeof(W),n,stdout)==n);
    }
    for (W k : out.passes) {
        Keys keys;
        if constexpr (New) build_keys<Audit>(k,data.anchor,keys);
        else generate<true,Audit>(k,data.old,data.lookup,keys);
        const size_t before = out.hits.size();
        assert(join<New>(k,data,keys,out));
        if constexpr (Audit) {
            exact_matches<New>(k,data,keys,out,before);
            if (k == out.passes.front() || k == out.passes.back()) emit(keys);
            if (k == out.passes.front()) {
                Results small, full;
                const Big x = w.injection[New];
                assert(keys[2].value() != keys[axes].value());
                assert((!join<New,true>(k,data,keys,small,x,1)));
                assert((join<New,true>(k,data,keys,full,x)));
                assert(small.hits.empty() && small.count == full.count && full.count == 2);
                assert(full.checks > full.count && full.hits[0] == Hit(k,0,0)
                       && full.hits[1] == Hit(k,1,0));
            }
        }
    }
    if constexpr (Audit) {
        W totals[] = {out.walked,out.checks,out.count};
        assert(std::fwrite(totals,sizeof(W),3,stdout)==3);
    }
    return out;
}

void time_panels(const Input& data, const Window (&windows)[6]) {
    using Clock = std::chrono::steady_clock;
    using Run = Results (*)(const Input&,const Window&);
    const Run runs[] = {screen<false>,screen<true>};
    for (U panel=0; panel<2; ++panel) {
        Results reference[3][2];
        U round = 0;
        for (U arm : {0,1,0,1,1,0,1,0,0,1}) {
            arm ^= panel;
            for (U i=0; i<3; ++i) {
                const U id = 3*panel+i;
                const auto start = Clock::now();
                const Results current = runs[arm](data,windows[id]);
                const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
                if (round < 2) reference[i][arm] = current;
                else {
                    assert(current == reference[i][arm]);
                    std::printf("%u %u %.9f\n",id,arm,elapsed);
                }
            }
            ++round;
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    Input data;
    read(data.old);
    read(data.lookup);
    read(data.mask[0]);
    data.anchor.load();
    read(data.mask[1]);
    read(data.params);
    Window windows[6];
    for (auto& w : windows) {
        read(w.first);
        read(w.injection);
        assert(w.first >= (W(1) << 48) && w.first <= (W(5) << 57)-width);
    }
    if (argc == 2) {
        assert(std::strcmp(argv[1],"--time")==0 && std::getchar()==EOF);
        time_panels(data,windows);
    } else {
        assert(argc==1);
        for (auto& w : windows) {
            screen<false,true>(data,w);
            screen<true,true>(data,w);
        }
        constexpr W nonunit = 281476923122178;
        Keys keys;
        Results out;
        build_keys<true>(nonunit,data.anchor,keys);
        emit(keys);
        assert(join<true>(nonunit,data,keys,out));
        assert(exact_matches<true>(nonunit,data,keys,out,0) == 5);
        assert(out.checks >= 5 && out.count == 0);
        W k;
        read(k);
        assert(std::getchar()==EOF && k >= (1u << 19) && k < (1u << 20));
        build_keys<true>(k,data.anchor,keys);
        Results restricted, full;
        assert(join<true>(k,data,keys,full));
        assert(full.count && exact_matches<true>(k,data,keys,full,0) == full.count);
        assert(!join<true>(k,data,keys,restricted,0,U(full.count-1)));
        assert(restricted.hits.empty() && restricted.count == full.count);
        Results replay;
        assert(join<true>(k,data,keys,replay) && replay == full);
        assert(std::fwrite(&full.count,sizeof(W),1,stdout)==1);
        for (auto [position,i,j] : full.hits) {
            assert(position == k);
            assert(std::fwrite(&i,sizeof(U),1,stdout)==1);
            assert(std::fwrite(&j,sizeof(U),1,stdout)==1);
        }
    }
}
