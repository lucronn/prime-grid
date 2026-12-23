#include "matched_screen.h"
#include "gfn_discovery_sign_tag.h"

#ifdef NDEBUG
#error This driver uses assertions to perform checked operations.
#endif

// Input and reference screen are the existing complete host benchmark.
namespace {
struct Truncated {
    Truncated(W, const U*) {}
    U tag(Digits d) const { return (d.a | (d.b << 29)) & 0x7fffffff; }
};

struct Signed {
    U q;
    Signed(W k, const U*) : q((U(k) << 24)+1) {}
    U tag(Digits d) const { return signed_tag(d, q); }
};

bool capture(W k, Digits& root) {
    const Digits q((Big(k) << 24)+1);
    const U length = inverse_gate::width(k)-6;
    const U prefix = 1+U((k-1) >> length);
    Digits x(W(1) << (87-prefix));
    const W suffix = W(0)-k;
    for (int j=int(length)-1; j>=0; --j)
        x = inverse_gate::square(x, q, U(suffix >> j)&1);
    root = Digits(0);
    for (U j=1; j<=22; ++j) {
        Digits before = x;
        x = inverse_gate::square(x, q, 0);
        if ((x.a & 0xffffff) < 65536) root = before;
    }
    return inverse_gate::is_one(k, inverse_gate::square(x, q, 0));
}

void planted(const Input& input, const Window& window) {
    const W k = window.control;
    Digits root;
    assert(capture(k, root));
    Join<true,true> job(k);
    const Position& p = job.position;
    job.root = Digits(root.value() % p.q);
    job.folded = job.multiply(job.root,job.root).value()+p.one.value() == p.q;
    assert(job.folded);
    Keys keys;
    job.initialize(k, input.plan, input.small);
    job.output(input.plan.left, false, keys.data());
    job.expand(input.plan);
    job.output(input.plan.right, true, keys.data()+axes);
    assert(job.calls == 14975);

    // a = 16xy has a^L = -1. Replacing x by x*a^2 reverses its H-th power.
    const Big x = (Big(window.high) << 64) | window.low;
    const Digits scale = p.multiply(Digits(16*input.plan.right.value[0]), p.scale);
    const Digits a = p.multiply(p.multiply(Digits(x),p.scale), scale);
    const Big other = p.multiply(p.multiply(a,a),Digits(x)).value();
    keys[0] = job.squares(p.multiply(Digits(x),p.scale), 22);
    keys[1] = job.squares(p.multiply(Digits(other),p.scale), 22);
    assert(keys[0].value()+keys[1].value() == p.q);
    assert(keys[axes].value() == keys[0].value() || keys[axes].value() == keys[1].value());
    const Big alias = keys[0].value() ^ (Big(1) << 32);
    assert(alias > 0 && alias < p.q && alias != keys[1].value());
    keys[2] = Digits(alias);
    const Signed index(k,input.params);
    for (U j=0; j<3; ++j) assert(index.tag(keys[j]) == index.tag(keys[axes]));
    Results full, small;
    assert((probe<true,Signed>(k,input,keys,full,x,capacity,other)));
    assert((!probe<true,Signed>(k,input,keys,small,x,1,other)));
    assert(small.hits.empty() && small.count == full.count);
    assert(full.checks > full.count);
    for (U i=0; i<3; ++i)
        assert(std::count(full.hits.begin(),full.hits.end(),Hit(k,i,0)) == (i<2));
    std::printf("Planted k, hits, checks %llu %llu %llu\n",
                (unsigned long long)k, (unsigned long long)full.count,
                (unsigned long long)full.checks);
}

template<int Arm>
Results comparison(const Input& input, W first) {
    Results result;
    for (const auto& row : input.rows) {
        for (U j=inverse_gate::first_strike(row,first); j<width; j+=row.stride)
            result.struck[j/32] |= 1u << (j%32);
    }
    std::vector<Digits> queue;
    for (U j=0; j<width; ++j) {
        if (result.struck[j/32] >> (j%32) & 1) continue;
        const W k = first+j;
        if constexpr (Arm == 2) {
            Digits root;
            if (!capture(k, root)) continue;
            queue.push_back(root);
        } else if (!inverse_gate::passes(k)) {
            continue;
        }
        result.passes.push_back(k);
    }
    for (size_t index=0; index<result.passes.size(); ++index) {
        const W k = result.passes[index];
        Keys keys;
        if constexpr (Arm == 2) {
            Join<true,false> job(k);
            const Position& p = job.position;
            const Big raw = queue[index].value();
            job.root = Digits(raw >= p.q ? raw-p.q : raw);
            job.folded = raw && job.multiply(job.root, job.root).value()+p.one.value() == p.q;
            job.initialize(k, input.plan, input.small);
            job.output(input.plan.left, false, keys.data());
            job.expand(input.plan);
            job.output(input.plan.right, true, keys.data()+axes);
            if (job.folded) {
                assert((probe<false,Signed>(k,input,keys,result)));
            } else {
                assert(probe(k,input,keys,result));
            }
        } else {
            generate<true,false>(k,input.plan,input.small,keys);
            if constexpr (Arm == 1) {
                assert((probe<false,Truncated>(k,input,keys,result)));
            } else {
                assert(probe(k,input,keys,result));
            }
        }
    }
    return result;
}
} // namespace

int main(int argc, char** argv) {
    Input data;
    Window windows[6];
    read(data.plan);
    read(data.small);
    read(data.large);
    read(data.factors);
    read(data.rows);
    read(data.params);
    read(windows);
    assert(std::getchar() == EOF);
    if (argc == 2 && std::strcmp(argv[1],"--controls")==0) {
        for (const auto& window : windows) planted(data,window);
        return 0;
    }
    assert(argc == 1);
    using Trial = Results (*)(const Input&, W);
    const Trial arms[] = {comparison<0>, comparison<1>, comparison<2>};
    const int orders[6][3] = {{0,1,2}, {2,1,0}, {1,2,0}, {0,2,1}, {2,0,1}, {1,0,2}};
    Results reference[6];
    for (int w=0; w<6; ++w) reference[w] = screen<3>(data, windows[w]);
    for (int round=-1; round<6; ++round) {
        for (int w=0; w<6; ++w) {
            const auto& expected = reference[w];
            for (const auto arm : orders[(round+6+w)%6]) {
                const auto start = std::chrono::steady_clock::now();
                const auto actual = arms[arm](data, windows[w].start);
                const double elapsed = std::chrono::duration<double>(
                    std::chrono::steady_clock::now()-start).count();
                assert(actual.struck == expected.struck && actual.passes == expected.passes);
                assert(actual.hits == expected.hits && actual.count == expected.count);
                if (arm == 0) assert(actual == expected);
                if (round >= 0)
                    std::printf("%d %d %d %.9f %zu %llu %llu %llu\n",
                                round, w, arm, elapsed, actual.passes.size(),
                                (unsigned long long)actual.walked,
                                (unsigned long long)actual.checks,
                                (unsigned long long)actual.count);
            }
        }
    }
}
