#include "replay_screen.h"

#ifdef NDEBUG
#error Enable checked I/O and validation.
#endif

namespace {
using Clock = std::chrono::steady_clock;
enum Path { Affine, Low, Guard };

struct Batch : Results {
    std::vector<U> pending;
    U generations = 0, overflow = 0;
};

struct Truncate {
    Truncate(W, const U*) {}
    U tag(Digits d) const { return (d.a | (d.b << 29)) & 0x7fffffff; }
};

void compact(const std::vector<uint8_t>& flags, std::vector<U>& pending) {
    pending.clear();
    pending.reserve(flags.size());
    for (U j=0; j<flags.size(); ++j)
        if (flags[j]) pending.push_back(j);
}

template<Path mode, bool plant>
bool join(W k, const Input& data, Batch& out, W limit, Big injected) {
    Keys keys;
    generate<true,false>(k,data.plan,data.small,keys);
    ++out.generations;
    const Position pos(k);
    if constexpr (plant) {
        const Big z = keys[axes].value(), delta = Big(1) << 31;
        keys[0] = pos.power(injected);
        keys[1] = pos.power(pos.q-injected);
        assert(keys[0].value() == z && keys[1].value() == z);
        keys[2] = Digits(z+delta < pos.q ? z+delta : z-delta);
        assert(keys[2].value() < pos.q && keys[2].value() != z);
    }

    using Hash = std::conditional_t<mode==Affine,Index,Truncate>;
    const Hash index(k,data.params);
    constexpr U end = 4095;
    std::array<U,2048> heads;
    std::array<U,axes> links;
    heads.fill(end);
    for (U i=0; i<axes; ++i) {
        const U tag = index.tag(keys[i]);
        U& head = heads[tag&2047];
        links[i] = ((tag >> 11) << 12) | head;
        head = i;
    }
    bool defer = false;
    for (U j=0; j<axes; ++j) {
        const U tag = index.tag(keys[axes+j]);
        U i = heads[tag&2047], visited = 0;
        while (i != end && (mode != Guard || visited < 10)) {
            assert(i < axes);
            const U link = links[i];
            ++visited;
            if ((link >> 12) == (tag >> 11)) {
                if constexpr (mode == Guard) {
                    defer = true;
                } else {
                    ++out.checks;
                    if constexpr (plant) {
                        if (i==2 && j==0) ++out.alias_checks;
                    }
                    const Big y = Big(data.plan.right.value[j]) << 4;
                    Big x = data.plan.left.value[i];
                    if constexpr (plant) {
                        if (i<2) x = i ? pos.q-injected : injected;
                    }
                    const Digits z = plant && i<2 ? pos.multiply(pos.power(x),pos.power(y))
                                                  : pos.power(x*y);
                    if (z.value()+pos.one.value() == pos.q) {
                        if (out.count < limit) out.hits.emplace_back(k,i,j);
                        ++out.count;
                    }
                }
            }
            assert((link&end) == end || (link&end) < i);
            i = link&end;
        }
        out.walked += visited;
        if constexpr (mode == Guard) defer |= i != end;
    }
    return defer;
}

template<Path mode, bool plant=false>
void process(const Input& data, Batch& out, W limit=capacity, Big injection=0) {
    for (;;) {
        if constexpr (mode == Guard) {
            std::vector<uint8_t> flags(out.passes.size());
            for (size_t idx=0; idx<flags.size(); ++idx)
                flags[idx] = join<Guard,plant>(out.passes[idx],data,out,limit,injection);
#ifdef QUEUE_STRESS
            assert(flags.size()>=4);
            std::fill_n(flags.begin(),4,1);
#endif
            compact(flags,out.pending);
            for (U idx : out.pending)
                join<Affine,plant>(out.passes[idx],data,out,limit,injection);
        } else {
            for (W k : out.passes) join<mode,plant>(k,data,out,limit,injection);
        }
        if (out.count <= limit) return;
        assert(out.overflow == 0 && out.hits.size() == limit);
        ++out.overflow;
        out.hits.clear();
        limit = out.count;
        out.count = 0;
    }
}

template<Path mode>
Batch measure(const Input& data, const Window& window) {
    Batch out;
    for (const auto& row : data.rows) {
        for (U j=inverse_gate::first_strike(row,window.start); j<width; j+=row.stride)
            out.struck[j/32] |= 1u << (j%32);
    }
    for (U j=0; j<width; ++j) {
        if ((out.struck[j/32] >> (j%32)) & 1) continue;
        const W k = window.start+j;
        if (inverse_gate::passes(k)) out.passes.push_back(k);
    }
    process<mode>(data,out);
    return out;
}

void injection(const Input& data, const Window& window) {
    const W k = window.control;
    const Big x = (Big(window.high)<<64) | window.low;
    Batch a, b, g;
    for (Batch* out : {&a,&b,&g}) out->passes.push_back(k);
    process<Affine,true>(data,a,capacity,x);
    process<Low,true>(data,b,capacity,x);
    process<Guard,true>(data,g,1,x);
    assert(g.overflow==1 && g.generations==4 && g.pending==std::vector<U>{0});
    assert(a.hits==g.hits && b.hits==g.hits && b.alias_checks==1);
    assert(g.count==g.hits.size() && g.count>=2);
    for (U i=0; i<3; ++i)
        assert(std::count(g.hits.begin(),g.hits.end(),Hit(k,i,0))==int(i<2));
    std::printf("PLANT %llu %zu %u %u\n",(unsigned long long)k,g.hits.size(),
                g.generations,g.overflow);
}

bool expected_flag(const Keys& keys) {
    std::array<U,2048> count{};
    std::array<U,axes> left;
    for (U i=0; i<axes; ++i) {
        left[i] = U(keys[i].value() % (Big(1)<<31));
        ++count[left[i]%2048];
    }
    std::sort(left.begin(),left.end());
    for (U j=0; j<axes; ++j) {
        const U tag = U(keys[axes+j].value() % (Big(1)<<31));
        if (count[tag%2048]>10 || std::binary_search(left.begin(),left.end(),tag))
            return true;
    }
    return false;
}

void audit(const Window& window, const Input& data, const Batch& actual) {
    std::array<U,width/32> struck;
    U count;
    read(struck);
    read(count);
    assert(count>=2 && struck==actual.struck && actual.passes.size()==count);
    std::vector<W> expected(count);
    assert(std::fread(expected.data(),sizeof(W),count,stdin)==count);
    assert(expected==actual.passes && expected.front()==window.control);
    std::vector<U> flags;
    size_t cursor = 0;
    for (U r=0; r<count; ++r) {
        const W k = expected[r];
        Keys keys;
        generate<true,false>(k,data.plan,data.small,keys);
        if (expected_flag(keys)) flags.push_back(r);
        Results row;
        while (cursor < actual.hits.size() && std::get<0>(actual.hits[cursor])==k)
            row.hits.push_back(actual.hits[cursor++]);
        row.count = row.hits.size();
        // The independent oracle scans left in ascending order and right in reverse.
        std::sort(row.hits.begin(),row.hits.end(),[](const Hit& a,const Hit& b) {
            if (std::get<1>(a)!=std::get<1>(b)) return std::get<1>(a)<std::get<1>(b);
            return std::get<2>(a)>std::get<2>(b);
        });
        check_hits(k,keys,row,0);
        if (r==0 || r+1==count) {
            for (Digits key : keys) {
                Big direct = 0;
                assert(std::fread(&direct,12,1,stdin)==1);
                assert(key.value()==direct);
            }
        }
    }
    assert(flags==actual.pending && cursor==actual.count && cursor==actual.hits.size());
    injection(data,window);
}
} // namespace

int main() {
    Input data;
    Window windows[4];
    read(data.plan);
    read(data.small);
    read(data.large);
    read(data.factors);
    read(data.rows);
    read(data.params);
    read(windows);
#ifdef QUEUE_STRESS
    assert(std::getchar()==EOF);
    using Run = Batch (*)(const Input&,const Window&);
    const Run runs[] = {measure<Affine>,measure<Guard>};
    for (int w : {0,3}) {
        Batch warm[2];
        for (int arm=0; arm<2; ++arm) warm[arm] = runs[arm](data,windows[w]);
        assert(warm[0].struck==warm[1].struck && warm[0].passes==warm[1].passes);
        assert(warm[0].hits==warm[1].hits && warm[0].count==warm[1].count);
        const std::vector<U> forced{0,1,2,3};
        assert(warm[1].pending==forced && warm[1].generations==warm[0].generations+4);
        for (int round=0; round<2; ++round) {
            for (int slot=0; slot<2; ++slot) {
                const int arm = round ^ slot ^ (w==3);
                const auto start = Clock::now();
                const auto result = runs[arm](data,windows[w]);
                const double seconds = std::chrono::duration<double>(Clock::now()-start).count();
                const auto& ref = warm[arm];
                assert(result==ref && result.pending==ref.pending && result.generations==ref.generations);
                std::printf("%d %d %d %u %.9f\n",w,round,arm,result.generations,seconds);
            }
        }
    }
#else
    std::vector<U> pending;
    compact(std::vector<uint8_t>(width,1),pending);
    assert(pending.size()==width && pending.front()==0 && pending.back()==width-1);
    compact(std::vector<uint8_t>(width,0),pending);
    assert(pending.empty());
    using Run = Batch (*)(const Input&,const Window&);
    const Run runs[] = {measure<Affine>,measure<Low>,measure<Guard>};
    const int order[6][3] = {{0,1,2},{2,1,0},{1,2,0},{0,2,1},{2,0,1},{1,0,2}};
    Batch warm[4][3];
    const auto start = Clock::now();
    for (int w=0; w<4; ++w) {
        for (int arm : order[w]) {
            auto& result = warm[w][arm];
            result = runs[arm](data,windows[w]);
            assert(result.generations == result.passes.size()+result.pending.size());
            std::printf("WORK %d %d %zu %zu %llu %llu %llu\n",w,arm,
                        result.passes.size(),result.pending.size(),
                        (unsigned long long)result.walked,(unsigned long long)result.checks,
                        (unsigned long long)result.count);
        }
        const auto& a = warm[w][Affine];
        for (const auto& out : warm[w]) {
            assert(out.struck==a.struck && out.passes==a.passes && out.hits==a.hits);
            assert(out.count==a.count);
        }
    }
    const auto warmed = Clock::now();
    for (int w=0; w<4; ++w) audit(windows[w],data,warm[w][Guard]);
    assert(std::getchar()==EOF);
    std::printf("WARMUP_AUDIT %.9f %.9f\n",std::chrono::duration<double>(warmed-start).count(),
                std::chrono::duration<double>(Clock::now()-warmed).count());
    for (int r=0; r<6; ++r) {
        for (int w=0; w<4; ++w) {
            for (int arm : order[(w+r)%6]) {
                const auto begin = Clock::now();
                const auto out = runs[arm](data,windows[w]);
                const double seconds = std::chrono::duration<double>(Clock::now()-begin).count();
                const auto& ref = warm[w][arm];
                assert(out==ref && out.pending==ref.pending && out.generations==ref.generations);
                assert(out.overflow==ref.overflow);
                std::printf("TIME %d %d %d %.9f\n",r,w,arm,seconds);
            }
        }
    }
#endif
}
