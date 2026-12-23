// The matched header is the archived host screen up to its timer.
#ifdef NDEBUG
#error This experiment requires assertions for reads, lookups and verification.
#endif
#include "matched_screen.h"
#include <ctime>

namespace {
struct Pair {
    uint16_t a, b;
};

struct Graph {
    uint16_t table[283076];
    U factors[8*5+254*7+50*2];
    Pair steps[1692], outputs[2*axes];
    uint16_t convert[499];
};

struct Products {
    Digits value[315+1692];
    Big transformed[499];
};

Big inverse128(Big q) {
    Big u = 2-q;
    u *= 2-q*u;
    u *= 2-q*u;
    return u;
}

U partial(Big x, Big u) {
    const U a = U(x), b = U(x>>32), c = U(x>>64);
    const U low = a*U(u>>96)+b*U(u>>64)+c*U(u>>32);
    return low+U(W(a)*U(u>>64)>>32)+U(W(b)*U(u>>32)>>32)+U(W(c)*U(u)>>32);
}

template<bool Shallow>
Digits canonical(Big x, Big q) {
    if constexpr (Shallow) {
        x %= q;
    } else {
        // A private (R/16 + q*t)/p may approach (1+2048/1621)q.
        if (x >= 2*q) x -= q;
    }
    assert(x && x < 2*q);
    return Digits(x);
}

// Coefficients and the signed column offsets come from gfn_balanced_groups.
Big root(W k, const Graph& graph, const U*& record, U length) {
    U columns[5];
    for (U& column : columns) column = *record++;
    for (U i=0; i<length; ++i) {
        const U p = *record++, offset = *record++;
        const U g = graph.table[offset+k%p];
        assert(g && g < p);
        for (U& column : columns) column += g*(*record++);
    }
    Big packed = 0;
    for (U i=0; i<4; ++i) {
        packed |= Big(columns[i]&262143) << (18*i);
        columns[i+1] += columns[i]>>18;
    }
    packed |= Big(columns[4])<<72;
    const Big h = packed>>17;
    return (h+(Big(k*W(h))<<24))&(radix-1);
}

template<bool Shallow, bool Audit>
void build(W k, const Input& data, const Graph& graph, Products& products,
           Join<true,Audit>& row) {
    auto* v = products.value;
    row.initialize_forward(data.plan);
    std::copy_n(row.cache+forward+1,255,v);
    const Big q = row.position.q;
    const U* record = graph.factors;
    for (U g=0; g<8; ++g) {
        const Big x = root(k,graph,record,g==7 ? 30 : 32);
        v[255+g] = row.squares(canonical<Shallow>(x,q),23);
    }
    for (U i=0; i<50; ++i) {
        const U p = *record++, offset = *record++;
        const U t = graph.table[offset+k%p];
        assert(t && t < p);
        const Big numerator = radix/16+q*t;
        const Big x = numerator/p;
        if constexpr (Audit) assert(x*p == numerator);
        v[263+i] = row.squares(canonical<Shallow>(x,q),23);
    }
    assert(record==std::end(graph.factors));
    v[313] = row.squares(Digits(Big(1)<<23),17);
    v[314] = row.squares(v[313],2);
    U index = 315;
    for (auto [a,b] : graph.steps)
        v[index++] = row.multiply(v[a],v[b]);
    assert(index==2007 && row.calls==8397);
}

template<bool Tags, bool Shallow, bool Audit=false>
void generate314(W k, const Input& data, const Graph& graph, Keys& keys, U* tags) {
    Join<true,Audit> row(k);
    Products products;
    build<Shallow>(k,data,graph,products,row);
    const auto& pos = row.position;
    if constexpr (Tags) {
        const Big inverse = inverse128(pos.q);
        assert(pos.q*inverse==1);
        for (U i=0; i<499; ++i)
            products.transformed[i] = products.value[graph.convert[i]].value()*inverse;
    }
    for (U i=0; i<2*axes; ++i) {
        const auto [a,b] = graph.outputs[i];
        const auto x = products.value[b];
        if constexpr (Tags)
            tags[i] = partial(x.value(),products.transformed[a]);
        if constexpr (!Tags || Audit) {
            const Digits y = products.value[graph.convert[a]];
            if constexpr (Tags) assert(products.transformed[a]*pos.q==y.value());
            const Big z = row.multiply(x,y).value();
            keys[i] = Digits(i<axes ? z : pos.q-z);
        }
    }
    if constexpr (!Tags || Audit) assert(row.calls==13197);
}

constexpr U end_link = 4095;
struct Buckets {
    U heads[2048], links[axes], bitmap[2048];

    void insert(U i, U tag) {
        U& head = heads[tag>>21];
        links[i] = ((tag>>1)<<12)|head;
        head = i;
    }

    U head(U bucket) const {
        return (heads[bucket>>1]>>(16*(bucket&1)))&end_link;
    }

    void finish() {
        // Sequential forward packing. Parallel stores require a read barrier.
        for (U b=0; b<1024; ++b)
            heads[b] = heads[2*b] | (heads[2*b+1]<<16);
        for (U b=0; b<2048; ++b) {
            U mask = 0;
            for (U i=head(b); i!=end_link; i=links[i]&end_link) {
                assert(i<axes);
                mask |= 1u<<(links[i]>>27);
            }
            bitmap[b] = mask;
        }
    }

    template<class Check>
    void probe(U r, Results& out, Check check) const {
        const U lo = r-10, first = lo>>21, last = r>>21;
        const U low = 1u<<((lo>>16)&31), high = 1u<<((r>>16)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U bucket = pass ? first : last;
            const U bits = pass ? low : (high | (first==last ? low : 0u));
            if (!(bitmap[bucket]&bits)) continue;
            for (U i=head(bucket); i!=end_link; i=links[i]&end_link) {
                ++out.walked;
                const U stored = (bucket<<21) | ((links[i]>>12)<<1);
                if (r-stored<=10) {
                    ++out.checks;
                    check(i);
                }
            }
        }
    }
};

template<bool Plant=false>
bool lookup(W k, const Input& data, U* tags, Results& out, Big injection=0, U limit=capacity) {
    Position pos(k);
    Buckets table;
    std::fill_n(table.heads,2048,end_link);
    if constexpr (Plant) {
        const Big u = pos.one.value()*inverse128(pos.q);
        tags[0] = tags[1] = tags[2] = partial(pos.power(injection).value(),u);
    }
    for (U i=0; i<axes; ++i) table.insert(i,tags[i]);
    table.finish();
    for (U j=0; j<axes; ++j) {
        table.probe(0u-tags[axes+j],out,[&](U i) {
            Big x = data.plan.left.value[i];
            if constexpr (Plant) {
                if (i<2) x = i ? pos.q-injection : injection;
            }
            const Big y = data.plan.right.value[j];
            const Digits z = Plant && i<2 ? pos.multiply(pos.power(x),pos.power(16*y))
                                           : pos.power(16*x*y);
            if (z.value() == pos.q-pos.one.value()) {
                if (out.count<limit) out.hits.emplace_back(k,i,j);
                ++out.count;
            }
        });
    }
    if (out.count<=limit) return true;
    out.hits.clear();
    return false;
}

void boundaries() {
    Buckets table;
    std::fill_n(table.heads,2048,end_link);
    std::vector<U> values;
    for (U edge : {0u,65536u,1u<<21,3u<<21,0xffe00000u,0xffff0000u}) {
        for (U i=0; i<32; ++i) {
            const U x = edge+i-16;
            table.insert(U(values.size()),x);
            values.push_back(x);
        }
    }
    table.finish();
    for (U r : values) {
        Results out;
        std::vector<U> actual, expected;
        table.probe(r,out,[&](U i) { actual.push_back(i); });
        for (U i=0; i<values.size(); ++i)
            if (r-(values[i]&~1u)<=10) expected.push_back(i);
        std::sort(actual.begin(),actual.end());
        assert(actual==expected);
    }
    for (W k : {W(1)<<20,W(1)<<48,(W(1)<<60)-1}) {
        const Big q = (Big(k)<<24)+1, inverse = inverse128(q);
        for (Big x : {Big(0),Big(1),q-1,q,2*q-1}) {
            for (Big y : {Big(0),Big(1),q-1,q,2*q-1}) {
                const U a = partial(x,inverse*y);
                const U b = partial(2*q-x,inverse*y);
                assert(0u-a-b<=9 && 0u-b-(a&~1u)<=10);
            }
        }
    }
}

void positive_controls(W k, const Input& data, const Window& w, U* tags, Keys keys) {
    const Position pos(k);
    const Big x = (Big(w.high)<<64)|w.low;
    keys[0] = keys[1] = pos.power(x);
    assert(keys[0].value()==keys[axes].value() && keys[2].value()!=keys[0].value());
    Results small, full;
    assert(!lookup<true>(k,data,tags,small,x,1) && small.hits.empty());
    assert(lookup<true>(k,data,tags,full,x));
    assert(full.count==small.count && full.count>=2 && full.checks>full.count);
    assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,0,0))==1);
    assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,1,0))==1);
    std::sort(full.hits.begin(),full.hits.end(),[](Hit a, Hit b) {
        if (std::get<1>(a)!=std::get<1>(b)) return std::get<1>(a)<std::get<1>(b);
        return std::get<2>(a)>std::get<2>(b);
    });
    check_hits(k,keys,full,0);
}

template<bool Shallow>
W verify(W k, const Input& data, const Graph& graph, Results& out, const Window* w) {
    Keys reference, exact, recovered;
    U tags[2*axes];
    if constexpr (Shallow) ordinary<false,true>(k,data.plan,reference);
    else generate<true>(k,data.plan,data.small,reference);
    generate314<false,Shallow,true>(k,data,graph,exact,nullptr);
    generate314<true,Shallow,true>(k,data,graph,recovered,tags);
    assert(std::memcmp(reference.data(),exact.data(),sizeof(Keys))==0);
    assert(std::memcmp(reference.data(),recovered.data(),sizeof(Keys))==0);
    Results full;
    assert(probe(k,data,reference,full));
    check_hits(k,reference,full,0);
    const auto first = out.hits.size();
    assert(lookup(k,data,tags,out));
    auto begin = out.hits.begin()+first;
    std::sort(begin,out.hits.end());
    std::sort(full.hits.begin(),full.hits.end());
    assert(std::equal(begin,out.hits.end(),full.hits.begin(),full.hits.end()));
    if (w) {
        for (auto key : reference) emit(key.value());
        if (!Shallow && k==w->control) positive_controls(k,data,*w,tags,reference);
    }
    return full.checks;
}

template<bool Shallow>
Results gate_window(const Input& data, const Window& w) {
    Results out;
    for (auto row : data.rows)
        for (U i=inverse_gate::first_strike(row,w.start); i<width; i+=row.stride)
            out.struck[i/32] |= 1u<<(i%32);
    for (U i=0; i<width; ++i) {
        if ((out.struck[i/32]>>(i%32))&1) continue;
        const W k = w.start+i;
        if (Shallow ? reference_euler(k) : inverse_gate::passes(k)) out.passes.push_back(k);
    }
    return out;
}

template<class T>
void write_value(const T& value) {
    assert(std::fwrite(&value,sizeof(T),1,stdout)==1);
}

template<bool Shallow>
void audit(const Input& data, const Graph& graph, const Window& w) {
    auto out = gate_window<Shallow>(data,w);
    assert(!out.passes.empty() && out.passes.front()==w.control);
    write_value(out.struck);
    write_value(U(out.passes.size()));
    for (W k : out.passes) write_value(k);
    W checks = 0;
    for (W k : out.passes) {
        const bool endpoint = k==w.control || k==out.passes.back();
        checks += verify<Shallow>(k,data,graph,out,endpoint ? &w : nullptr);
    }
    write_value(out.walked);
    write_value(out.checks);
    write_value(out.count);
    write_value(checks);
    for (auto [k,i,j] : out.hits) {
        write_value(k);
        write_value(i);
        write_value(j);
    }
}

template<bool Tags>
Results candidate(const Input& data, const Graph& graph, const Window& w) {
    auto out = gate_window<false>(data,w);
    for (W k : out.passes) {
        Keys keys;
        U tags[2*axes];
        generate314<Tags,false>(k,data,graph,keys,tags);
        if constexpr (Tags) assert(lookup(k,data,tags,out));
        else assert(probe(k,data,keys,out));
    }
    return out;
}

void measure(const Input& data, const Graph& graph, const Window& w, U panel) {
    using Clock = std::chrono::steady_clock;
    Results controls[3];
    std::vector<Hit> reference;
    for (int round=-1; round<6; ++round) {
        for (int slot=0; slot<3; ++slot) {
            uint8_t arm = slot;
            if (round>=0) read(arm);
            assert(arm<3);
            const auto cpu = std::clock();
            const auto start = Clock::now();
            Results value = arm==0 ? screen<3>(data,w) :
                            arm==1 ? candidate<false>(data,graph,w) : candidate<true>(data,graph,w);
            const double wall = std::chrono::duration<double>(Clock::now()-start).count();
            const double seconds = double(std::clock()-cpu)/CLOCKS_PER_SEC;
            if (round<0) controls[arm] = value;
            assert(value==controls[arm]);
            assert(value.struck==controls[0].struck && value.passes==controls[0].passes);
            std::sort(value.hits.begin(),value.hits.end());
            if (round<0 && arm==0) reference = value.hits;
            assert(value.hits==reference);
            if (round>=0) std::printf("%u %d %u %.9f %.9f\n",panel,round,arm,seconds,wall);
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    static Input data;
    static Graph graph;
    Window windows[8];
    read(data.plan);
    read(data.small);
    read(data.large);
    read(data.factors);
    read(data.rows);
    read(data.params);
    read(graph.table);
    read(graph.factors);
    read(graph.steps);
    read(graph.outputs);
    read(graph.convert);
    read(windows);
    U extra;
    read(extra);
    if (argc==1) {
        boundaries();
        for (U i=0; i<6; ++i) audit<false>(data,graph,windows[i]);
        for (U i=6; i<8; ++i) audit<true>(data,graph,windows[i]);
    }
    for (U i=0; i<extra; ++i) {
        W k;
        read(k);
        if (argc==1) {
            Results out;
            verify<false>(k,data,graph,out,nullptr);
        }
    }
    if (argc==1) write_value(extra);
    else {
        assert(argc==2 && std::strcmp(argv[1],"--time")==0);
        for (U i=0; i<6; ++i) measure(data,graph,windows[i],i);
    }
    assert(std::getchar()==EOF);
}
