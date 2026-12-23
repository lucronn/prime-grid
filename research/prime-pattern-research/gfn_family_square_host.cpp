// Replay the three progression screens on a single host thread.
#include "incumbent.hpp"
#include <array>
#include <ctime>
#include <iostream>
#include <set>

namespace {
constexpr U max_columns = 3000, heads = 1024;
constexpr U own_bytes = (max_columns+7)/8;
constexpr U slots = 1246;
constexpr W ladder_cut = W(1)<<48;

template<class T>
void read_items(T* dest, size_t count) {
    std::cin.read(reinterpret_cast<char*>(dest), sizeof(T)*count);
    require(std::cin.good(), "short input");
}

struct Pair { U a, b; };

struct Graph {
    U seeds, products, scale, columns, raw, transformed;
    W base[363];
    Pair ops[883], key[side+max_columns];
    U direct[586], convert[318], index[max_columns];
    Big x[side];
    W y[max_columns];
    unsigned char owner[side][own_bytes];

    void load_plan() {
        U sizes[6];
        read_items(sizes, 6);
        seeds = sizes[0];
        products = sizes[1];
        scale = sizes[2];
        columns = sizes[3];
        raw = sizes[4];
        transformed = sizes[5];
        require((seeds==363 || seeds==258) && products<=883 && columns<=max_columns &&
                scale>=seeds && scale<seeds+products && raw<=586 && transformed<=318, "dimensions");
        read_items(base, seeds);
        read_items(ops, products);
        read_items(direct, raw);
        read_items(convert, transformed);
        read_items(key, side+columns);
        read_items(index, columns);
        read_items(x, side);
        read_items(y, columns);
        read_items(owner, side);
        require(base[0]==2 && base[1]==5, "seed order");
        for (U i=0; i<products; ++i)
            require(std::max(ops[i].a,ops[i].b)<seeds+i, "forward reference");
        for (U i=0; i<raw; ++i) require(direct[i]<seeds+products,"raw id");
        for (U i=0; i<transformed; ++i) require(convert[i]<seeds+products,"transformed id");
        for (U i=0; i<side+columns; ++i)
            require(key[i].a<raw && key[i].b<transformed,"term id");
        for (U j=0; j<columns; ++j)
            require(index[j]<max_columns && (!j || index[j]>index[j-1]),"column id");
    }

    bool eligible(U i, U j) const {
        const U col = index[j];
        return (owner[i][col/8] >> (col%8)) & 1u;
    }
};

struct Table {
    U head[heads], bitmap[heads], link[side];

    void clear() {
        std::fill(head, head+heads, end);
        std::fill(bitmap, bitmap+heads, 0);
    }

    void insert(U tag, U i) {
        const U bucket = tag>>22;
        bitmap[bucket] |= 1u<<((tag>>17)&31);
        link[i] = ((tag>>2)<<12) | head[bucket];
        head[bucket] = i;
    }

    template<class Visit>
    bool probe(U r, Visit visit) const {
        const U lo = r-12;
        const U first = lo>>22, last = r>>22;
        const U left = 1u<<((lo>>17)&31);
        const U right = 1u<<((r>>17)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U bucket = pass ? first : last;
            const U bits = pass ? left : (right | (first==last ? left : 0u));
            if (!(bitmap[bucket]&bits)) continue;
            U count = 0;
            for (U i=head[bucket]; i!=end; i=link[i]&end) {
                if (i>=side || ++count>side) return false;
                const U stored = (bucket<<22) | ((link[i]>>12)<<2);
                if (r-stored<=12) visit(i);
            }
        }
        return true;
    }
};

static_assert(sizeof(Table)==(2*heads+side)*sizeof(U));

U tag(Big x, Big u) {
    return fingerprint::tag(U(x), U(x>>32), U(x>>64),
                            U(u), U(u>>32), U(u>>64), U(u>>96));
}

void boundaries() {
    Table table;
    for (U boundary : {0u, 1u<<17, 1u<<22, 0xffff0000u}) {
        for (U i=0; i<=12; ++i) {
            table.clear();
            const U r = boundary+i;
            std::set<U> expected, seen;
            for (U delta=0; delta<18; ++delta) {
                const U v = r-delta;
                table.insert(v,delta);
                if (r-(v&~3u)<=12) expected.insert(delta);
            }
            require(table.probe(r,[&](U j){ require(seen.insert(j).second,"double walk"); })
                    && seen==expected, "boundary mismatch");
        }
    }
    table.clear();
    table.insert(0,0);
    table.link[0] = 0;
    require(!table.probe(0,[](U){}), "cyclic chain accepted");
    table.head[0] = side;
    require(!table.probe(0,[](U){}), "invalid head accepted");
}

// The physical t index for the square grid denotes position 2t in the
// incumbent's shift-22 arithmetic. Only the mask needs new origins.
std::vector<uint4> square_mask() {
    auto rows = mask_rows();
    for (auto& row : rows) {
        const U p = row.x, origin = row.z%p;
        const U shifted = (origin+(origin&1)*p)/2;
        row.z = row.z-origin+shifted;
        require(((W(shifted)<<23)+1)%p==0,"mask origin");
    }
    return rows;
}

struct Exact {
    // Full keys and all hits, checked outside timing.
    W hash = 0;
    U head[2048], link[side];
    Big values[side];
    std::vector<std::pair<U,U>> hits;

    void clear() { std::fill(head,head+2048,end); }

    void add(U i, Big x) {
        const U k = U(x)&2047;
        values[i] = x;
        link[i] = head[k];
        head[k] = i;
    }

    void lookup(const Graph& g, U j, Big x) {
        for (U i=head[U(x)&2047]; i!=end; i=link[i])
            if (values[i]==x && g.eligible(i,j)) hits.emplace_back(i,g.index[j]);
    }
};

W digest(W hash, Big x) {
    return fold(fold(fold(hash,U(x)),U(x>>32)),U(x>>64));
}

void plant(const Position& p, Big y, Big root, Big y_key) {
    // Give two true inputs and one false input the same tag. The key is
    // computed in the complementary scale of the real first column.
    Table table;
    table.clear();
    const Big inverse = fingerprint::inverse128(p.q);
    const Big unit = inverse*p.one.value();
    for (U i=0; i<3; ++i) table.insert(tag(p.q-y_key, unit),i);
    U found = 0, accepted = 0;
    require(table.probe(0u-tag(y_key,unit), [&](U i){
        found |= 1u<<i;
        // Include a high limb across the 87-bit split for both true
        // inputs and the false multiple of q.
        const Big high = ((Big(1)<<127)/p.q)*p.q;
        const Big x = i==0 ? high+root : (i==1 ? high-root : high);
        if (confirm(p,x,y)) accepted |= 1u<<i;
    }),"control probe");
    require(found==7 && accepted==3,"planted confirmation");
}

template<bool Audit>
W square_join(const Graph& g, W t, U multiplier, Output& out, Hit* records, Big root) {
    const Position p(2*t);
    Digits node[slots];
    for (U i=0; i<g.seeds; ++i) {
        // For 2 and 5 retain the N-th power. All other seeds denote p^2.
        // A fourth power of a variable prime would exceed the radix.
        const Big v = g.base[i];
        Digits z = p.multiply(Digits(v*v), p.scale);
        for (U s=0; s<(i<g.seeds-58 ? 20u : 21u); ++s)
            z = inverse_gate::square(z,p.modulus,0);
        const Big n = z.value();
        node[i] = Digits(n>=p.q ? n-p.q : n);
    }
    const Digits five = node[1];
    node[1] = p.multiply(five,five);
    for (U j=0; j<g.products; ++j) {
        const auto op = g.ops[j];
        Digits v = p.multiply(node[op.a],node[op.b]);
        if (g.seeds+j==g.scale && multiplier==5) v = p.multiply(v,five);
        node[g.seeds+j] = v;
    }

    Table table;
    table.clear();
    const Big inverse = fingerprint::inverse128(p.q);
    Big raw[586], transformed[318];
    for (U i=0; i<g.raw; ++i) raw[i] = node[g.direct[i]].value();
    for (U i=0; i<g.transformed; ++i) transformed[i] = inverse*node[g.convert[i]].value();
    using Match = std::pair<U,U>;
    std::vector<Match> actual;
    Exact exact;
    if constexpr (Audit) exact.clear();
    for (U i=0; i<side+g.columns; ++i) {
        const auto term = g.key[i];
        const Big x = raw[term.a], u = transformed[term.b];
        const U value = tag(x,u);
        if constexpr (Audit) {
            require(x<p.q && p.q*u<p.q,"canonical operand");
            const Big z = p.multiply(Digits(x),Digits(p.q*u)).value();
            const Big key = i<side || !z ? z : p.q-z;
            exact.hash = digest(exact.hash,key);
            if (i<side) exact.add(i,key);
            else exact.lookup(g,i-side,key);
            if (i==side && root) plant(p,Big(g.y[0])*multiplier,root,z);
        }
        if (i<side) {
            table.insert(value,i);
            continue;
        }
        const U j = i-side;
        require(table.probe(0u-value,[&](U row) {
            if (!g.eligible(row,j)) return;
            ++out.checks;
            if (confirm(p,g.x[row],Big(multiplier)*g.y[j])) {
                require(out.hits<capacity,"overflow");
                records[out.hits++] = {t,row,g.index[j]};
                if constexpr (Audit) actual.emplace_back(row,g.index[j]);
            }
        }),"chain");
    }
    if constexpr (Audit) {
        std::sort(actual.begin(),actual.end());
        std::sort(exact.hits.begin(),exact.hits.end());
        require(actual==exact.hits,"exact join mismatch");
        return exact.hash;
    }
    return 0;
}

struct Panel {
    W start, sample;
    Big root;
    U bits;
};

struct Run {
    U mask_count = 0, passes = 0;
    W pass_hash = 0, key_hash = 0, hit_hash = 0;
    Output out{};
};

Grid incumbent;
Graph graph[2];
Hit records[capacity];
Digits keys[2*side];

template<bool Audit>
Run evaluate(const Panel& panel, U arm, const std::vector<uint4>& mask) {
    Run result;
    Output& out = result.out;
    const W first = panel.start;
    bool marked[width]{};
    for (const auto& row : mask)
        for (U j=gate_detail::first_strike(row,first); j<width; j+=row.w)
            marked[j] = true;
    W positions[width];
    for (U i=0; i<width; ++i) {
        if (marked[i]) continue;
        ++result.mask_count;
        const W t = first+i, k = arm ? 2*t : t;
        if (k<ladder_cut ? gate_detail::euler(k) : inverse_gate::passes(k)) {
            positions[result.passes++] = t;
            result.pass_hash = fold(result.pass_hash,t);
        }
    }

    require(result.passes>0, "empty panel");
    if (!arm) {
        for (blockIdx.x=0; blockIdx.x<result.passes; ++blockIdx.x)
            fingerprint::screen(positions,&incumbent,{},&out,records,nullptr);
        if constexpr (Audit) {
            Output baseline{};
            for (blockIdx.x=0; blockIdx.x<result.passes; ++blockIdx.x)
                join<true>(positions,&incumbent,{},&baseline,records,nullptr);
            require(!baseline.errors && !baseline.hits && !out.hits,"incumbent join mismatch");
            // Unaltered archived control outputs all original keys before planting.
            blockIdx.x = 0;
            const W sample = positions[0];
            Control control{};
            control.k = sample;
            control.bits = panel.bits;
            fingerprint::screen(&sample,&incumbent,control,&baseline,records,keys);
            for (Digits key : keys) result.key_hash = digest(result.key_hash,key.value());
        }
    } else {
        const U multiplier = panel.bits==40 ? 1 : 5;
        for (U i=0; i<result.passes; ++i) {
            const W t = positions[i];
            const bool sample = Audit && t==panel.sample;
            const W hash = square_join<Audit>(graph[arm-1],t,multiplier,out,records,
                                             sample ? panel.root : 0);
            if (sample) result.key_hash = hash;
        }
    }
    require(!out.errors && out.hits<=capacity && result.passes,"bad output");
    std::sort(records,records+out.hits,[](Hit a, Hit b){
        return std::tie(a.k,a.i,a.j)<std::tie(b.k,b.i,b.j);
    });
    for (W i=0; i<out.hits; ++i) {
        auto h = records[i];
        result.hit_hash = fold(fold(fold(result.hit_hash,h.k),h.i),h.j);
    }
    return result;
}

template<bool Audit>
void run() {
    load(incumbent);
    for (auto& g : graph) g.load_plan();
    const auto old_mask = mask_rows(), new_mask = square_mask();
    if constexpr (Audit) boundaries();

    U count;
    read_items(&count,1);
    for (U i=0; i<count; ++i) {
        W line[5];
        read_items(line,5);
        const Panel panel{line[0],line[1],Big(line[2]) | Big(line[3])<<64,U(line[4])};
        const U n = Audit ? (panel.bits==40 ? 2 : 3) : (i ? 6 : 3);
        for (U j=0; j<n; ++j) {
            U arm;
            read_items(&arm,1);
            require(arm<=2 && (arm || panel.bits!=40),"invalid arm");
            const auto begin = Clock::now();
            const auto ticks = std::clock();
            const Run result = evaluate<Audit>(panel,arm,arm ? new_mask : old_mask);
            const double cpu = double(std::clock()-ticks)/CLOCKS_PER_SEC;
            const double wall = std::chrono::duration<double>(Clock::now()-begin).count();
            std::printf("%u %u %u %u %llu %llu %llu %llu %llu %.9f %.9f\n",
                        i,arm,result.mask_count,result.passes,Print(result.pass_hash),
                        Print(result.key_hash),result.out.checks,result.out.hits,
                        Print(result.hit_hash),cpu,wall);
            if constexpr (Audit) {
                for (W k=0; k<result.out.hits; ++k) {
                    const Hit h = records[k];
                    std::printf("H %llu %u %u\n",Print(h.k),h.i,h.j);
                }
            }
        }
    }
    require(std::cin.peek()==EOF,"extra input");
}
} // namespace

int main(int argc, char** argv) {
    if (argc==1) run<true>();
    else if (argc==2 && std::strcmp(argv[1],"--time")==0) run<false>();
    else return 1;
}
