#include "replay_screen.h"

#ifdef NDEBUG
#error Assertions guard input, output and every table probe.
#endif

namespace {
using Clock = std::chrono::steady_clock;

struct Low {
    Low(W, const U*) {}
    U tag(Digits d) const { return (d.a | (d.b << 29)) & 0x7fffffff; }
};

template<class Tag>
Results check_plant(W k, const Input& data, const Keys& keys, Big x) {
    Results small, full;
    assert((!probe<true,Tag>(k,data,keys,small,x,1)));
    assert(small.hits.empty() && small.count >= 2);
    assert((probe<true,Tag>(k,data,keys,full,x)));
    assert(full.count == small.count && full.checks == small.checks);
    for (U i=0; i<3; ++i)
        assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,i,0)) == (i<2));
    check_hits(k,keys,full,0);
    return full;
}

void plant(const Window& window, const Input& data, Keys keys) {
    const W k = window.control;
    const Position pos(k);
    const Big x = (Big(window.high) << 64) | window.low;
    const Big z = keys[axes].value();
    keys[0] = pos.power(x);
    keys[1] = pos.power(pos.q-x);
    assert(keys[0].value() == z && keys[1].value() == z && keys[2].value() != z);
    const Big offset = Big(1) << 31;
    keys[2] = Digits(z+offset < pos.q ? z+offset : z-offset);
    const Low tag(k,data.params);
    assert(keys[2].value() < pos.q && tag.tag(keys[2]) == tag.tag(keys[axes]));
    const auto affine = check_plant<Index>(k,data,keys,x);
    const auto low = check_plant<Low>(k,data,keys,x);
    assert(affine.hits == low.hits && low.alias_checks == 1 && low.checks > low.count);
    std::printf("PLANT %llu %llu %llu %llu\n", (unsigned long long)k,
                (unsigned long long)low.count, (unsigned long long)affine.checks,
                (unsigned long long)low.checks);
}

void audit(const Window& window, const Input& data, const Results& reference) {
    std::array<U,width/32> struck;
    read(struck);
    U count;
    read(count);
    assert(struck == reference.struck && count == reference.passes.size());
    assert(count >= 2 && reference.passes.front() == window.control);
    std::vector<W> expected(count);
    assert(std::fread(expected.data(),sizeof(W),count,stdin) == count);
    assert(expected == reference.passes);
    size_t cursor = 0;
    for (W k : expected) {
        Keys keys;
        Seeds seeds;
        wide_join<false>(k,data,keys,seeds);
        Results row;
        while (cursor < reference.hits.size() && std::get<0>(reference.hits[cursor]) == k)
            row.hits.push_back(reference.hits[cursor++]);
        row.count = row.hits.size();
        check_hits(k,keys,row,0);
        if (k == expected.front() || k == expected.back()) {
            for (Digits key : keys) {
                Big direct = 0;
                assert(std::fread(&direct,12,1,stdin) == 1);
                assert(key.value() == direct);
            }
        }
        if (k == window.control) plant(window,data,keys);
    }
    assert(cursor == reference.hits.size() && cursor == reference.count);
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
    using Run = Results (*)(const Input&,const Window&);
    const Run run[] = {screen<4,false,Index>, screen<4,false,Low>};
    Results warm[4][2];
    const auto start = Clock::now();
    for (int w=0; w<4; ++w) {
        for (int arm=0; arm<2; ++arm) {
            Results& out = warm[w][arm];
            out = run[arm](data,windows[w]);
            std::printf("WORK %d %d %llu %llu %llu\n",w,arm,(unsigned long long)out.walked,
                        (unsigned long long)out.checks,(unsigned long long)out.count);
        }
        const auto& a = warm[w][0];
        const auto& b = warm[w][1];
        assert(a.struck == b.struck && a.passes == b.passes);
        assert(a.hits == b.hits && a.count == b.count);
    }
    const auto warmed = Clock::now();
    for (int w=0; w<4; ++w) audit(windows[w],data,warm[w][0]);
    assert(std::getchar() == EOF);
    std::printf("WARMUP_AUDIT %.9f %.9f\n",std::chrono::duration<double>(warmed-start).count(),
                std::chrono::duration<double>(Clock::now()-warmed).count());
    const int first[] = {0,1,1,0};
    for (int round=0; round<4; ++round) {
        for (int w=0; w<4; ++w) {
            for (int slot=0; slot<2; ++slot) {
                const int arm = first[round] ^ (w & 1) ^ slot;
                const auto begin = Clock::now();
                const auto actual = run[arm](data,windows[w]);
                const double seconds = std::chrono::duration<double>(Clock::now()-begin).count();
                assert(actual == warm[w][arm]);
                std::printf("TIME %d %d %d %.9f\n",round,w,arm,seconds);
            }
        }
    }
}
