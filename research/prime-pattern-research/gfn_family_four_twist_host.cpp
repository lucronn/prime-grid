// Serial synthetic 5C benchmark and real 32-to-40-bit fourth-power screen.
#include <ctime>
#include <iostream>
#include <set>
#include "incumbent.hpp"

namespace {
#include "twist_shape.hpp"
static_assert(count <= side && left <= seeds && left_transforms <= transforms);
struct Pair { U i, j; };

struct Graph {
    U prime[seeds], x[count], y[count];
    Pair products[steps], terminals[2*count];
    U operand[transforms];

    void read() {
        std::cin.read(reinterpret_cast<char*>(this), sizeof(*this));
        require(std::cin.good(), "short graph");
        for (U i=0; i<steps; ++i)
            require(std::max(products[i].i,products[i].j)<seeds+left+i, "forward reference");
        for (auto id : operand) require(id<seeds+left+steps, "operand");
        for (auto pair : terminals)
            require(pair.i<transforms && pair.j<seeds+left+steps, "terminal");
    }
};

struct Report {
    W mask = 0, passed = 0, hash = 0, sample = 0, hits = 0;
    Output out{};
};

Graph graph;
Grid control;
Hit records[capacity];

Big fourth(Big n) {
    const Big square = n*n;
    return square*square;
}

Digits power(const Position& p, Big base, U squares) {
    Digits a = p.multiply(Digits(base),p.scale);
    for (U i=0; i<squares; ++i) a = inverse_gate::square(a,p.modulus,0);
    const Big v = a.value();
    return Digits(v>=p.q ? v-p.q : v);
}

void inverse_batch(const Position& p, W t, Digits* node) {
    // For prime q>1321 all seeds are units, and the product A of the
    // left powers satisfies A^(2t)=1. Check A^(2t-1) before expanding.
    Digits prefix[left];
    prefix[0] = node[0];
    for (U i=1; i<left; ++i) prefix[i] = p.multiply(prefix[i-1],node[i]);
    const Digits root = prefix[left-1];
    Digits inverse = root;
    const W exponent = 2*t-1;
    for (int i=62-__builtin_clzll(exponent); i>=0; --i) {
        inverse = p.multiply(inverse,inverse);
        if ((exponent>>i)&1) inverse = p.multiply(inverse,root);
    }
    require(p.multiply(root,inverse).value()==p.one.value(), "batch inverse failed");
    for (U i=left-1; i>0; --i) {
        node[seeds+i] = p.multiply(inverse,prefix[i-1]);
        inverse = p.multiply(inverse,node[i]);
    }
    node[seeds] = inverse;
}

template<bool Audit, U Scale=20>
void twist(W t, Report& report, bool sample) {
    const Position p(4*t);
    Digits node[seeds+left+steps];
    for (U i=0; i<seeds; ++i) {
        const Big base = fourth(graph.prime[i]);
        node[i] = power(p,base*base,20);
    }
    inverse_batch(p,t,node);
    for (U i=0; i<steps; ++i) {
        const Pair pair = graph.products[i];
        node[seeds+left+i] = p.multiply(node[pair.i],node[pair.j]);
    }
    const Big inv = fingerprint::inverse128(p.q);
    const Digits scale = power(p,fourth(fourth(Scale)),17);
    Big transformed[transforms];
    for (U i=0; i<transforms; ++i) {
        Digits a = node[graph.operand[i]];
        if (i>=left_transforms) a = p.multiply(a,scale);
        transformed[i] = inv*a.value();
    }

    Table table;
    table.clear();
    for (U i=0; i<2*count; ++i) {
        const auto term = graph.terminals[i];
        const Big raw = node[term.j].value(), u = transformed[term.i];
        const U r = tag(raw,u);
        if constexpr (Audit) {
            if (sample) {
                require(raw<p.q && p.q*u<p.q, "noncanonical term");
                const Big a = p.multiply(Digits(raw),Digits(p.q*u)).value();
                report.sample = digest(report.sample, i<count ? a : p.q-a);
            }
        }
        if (i<count) {
            table.insert(r,i);
            continue;
        }
        const U col = i-count;
        require(table.probe(0u-r,[&](U row) {
            ++report.out.checks;
            if (confirm(p,Scale*fourth(graph.x[row]),fourth(graph.y[col]))) {
                require(report.out.hits<capacity,"overflow");
                records[report.out.hits++] = {t,row,col};
            }
        }), "chain");
    }
}

// The driver supplies certified primes q=1+2^24 t. Emit a header for
// every position, including those with no matching pair.
void census() {
    graph.read();
    boundaries();
    U previous=255, t;
    while (std::cin >> t) {
        require(previous<t && t<(1u<<16), "census range");
        Report report;
        twist<false,4>(t,report,false);
        auto& out=report.out;
        require(!out.errors && out.checks<=count*count && out.hits<=out.checks, "bad counts");
        std::sort(records,records+out.hits,[](const Hit& a, const Hit& b) {
            return std::tie(a.i,a.j)<std::tie(b.i,b.j);
        });
        const U header[]={t,U(out.checks),U(out.hits)};
        require(std::fwrite(header,sizeof(header),1,stdout)==1,"census header");
        for (U n=0; n<out.hits; ++n) {
            const auto& h=records[n];
            const U hit[]={t,h.i,h.j};
            require(std::fwrite(hit,sizeof(hit),1,stdout)==1,"census hit");
        }
        previous=t;
    }
    require(std::cin.eof() && std::fflush(stdout)==0,"census stream");
}

template<bool Audit>
Report evaluate(W start, U arm, const std::vector<uint4>& mask_rows) {
    Report result;
    bool struck[width]{};
    for (auto row : mask_rows)
        for (U j=gate_detail::first_strike(row,start); j<width; j+=row.w) struck[j]=true;
    W positions[width];
    for (U j=0; j<width; ++j) {
        if (struck[j]) continue;
        ++result.mask;
        const W t = start+j, k = arm ? 4*t : t;
        // Above 84 bits the lazy doubled-square bound no longer applies.
        const bool general = k<(W(1)<<48) || k>=(W(1)<<62);
        if (general ? gate_detail::euler(k) : inverse_gate::passes(k)) {
            positions[result.passed++] = t;
            result.hash = fold(result.hash,t);
        }
    }
    require(result.passed>0, "empty panel");
    if (arm) {
        for (U i=0; i<result.passed; ++i) twist<Audit>(positions[i],result,i==0);
    } else {
        for (blockIdx.x=0; blockIdx.x<result.passed; ++blockIdx.x)
            fingerprint::screen(positions,&control,{},&result.out,records,nullptr);
        if constexpr (Audit) {
            Digits keys[2*side];
            Control sample{};
            sample.k = positions[0];
            Output out{};
            blockIdx.x = 0;
            fingerprint::screen(positions,&control,sample,&out,records,keys);
            require(!out.errors && !out.hits && !result.out.hits, "control audit");
            for (auto key : keys) result.sample = digest(result.sample,key.value());
        }
    }
    require(!result.out.errors && result.out.hits<=capacity,"bad output");
    std::sort(records,records+result.out.hits,[](Hit a, Hit b){
        return std::tie(a.k,a.i,a.j)<std::tie(b.k,b.i,b.j);
    });
    for (U i=0; i<result.out.hits; ++i) {
        const auto& h = records[i];
        result.hits = fold(fold(fold(result.hits,h.k),h.i),h.j);
    }
    return result;
}

template<bool Audit>
void run() {
    graph.read();
    load(control);
    const auto old = mask_rows();
    auto changed = old;
    for (auto& row : changed) {
        const U p = row.x, origin = row.z % p;
        U next = origin;
        for (U i=0; i<2; ++i) next = (next+(next&1)*p)/2;
        row.z = row.z-origin+next;
        require(((W(next)<<24)+1)%p==0, "mask origin");
    }
    if constexpr (Audit) boundaries();
    W start;
    U arm;
    while (std::cin >> start >> arm) {
        require(arm<2 && start>=1<<20 && start+width<=(W(1)<<61), "input");
        const auto begin = Clock::now();
        const auto ticks = std::clock();
        const auto r = evaluate<Audit>(start,arm,arm ? changed : old);
        const double cpu = double(std::clock()-ticks)/CLOCKS_PER_SEC;
        const double wall = std::chrono::duration<double>(Clock::now()-begin).count();
        std::printf("%llu %u %llu %llu %llu %llu %llu %llu %llu %.9f %.9f\n",
                    Print(start),arm,Print(r.mask),Print(r.passed),Print(r.hash),Print(r.sample),
                    r.out.checks,r.out.hits,Print(r.hits),cpu,wall);
        if constexpr (Audit) {
            for (U i=0; i<r.out.hits; ++i)
                std::printf("H %llu %u %u\n",Print(records[i].k),records[i].i,records[i].j);
        }
    }
    require(std::cin.eof(),"invalid schedule");
}
} // namespace

int main(int argc, char** argv) {
    if (argc==1) run<true>();
    else if (argc==2 && std::strcmp(argv[1],"--time")==0) run<false>();
    else if (argc==2 && std::strcmp(argv[1],"--census")==0) census();
    else return 1;
}
