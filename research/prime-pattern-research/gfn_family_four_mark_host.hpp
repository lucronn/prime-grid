// Included after the archived control and fourth-power kernels in the serial driver.
namespace shared_scale {
#include "marked_shape.hpp"
Plan<steps,1> graph;
}

static_assert(count == shared_scale::count && seeds == shared_scale::seeds &&
              left == shared_scale::left && transforms == shared_scale::transforms &&
              left_transforms == shared_scale::left_transforms);
static_assert(shared_scale::twist_slot == seeds+left && shared_scale::two_slot == 0 &&
              shared_scale::five_slot == 1 && shared_scale::steps == steps+34);

struct Canonical {
    using Value = Digits;
    static constexpr U radius = 12;
    const Position& p;

    Value convert_seed(Big x) const { return p.multiply(Digits(x),p.scale); }
    Value multiply(Value x, Value y) const { return p.multiply(x,y); }
    Value square(Value x) const { return inverse_gate::square(x,p.modulus,0); }
    Value finish(Value x) const {
        const Big v = x.value();
        return Digits(v>=p.q ? v-p.q : v);
    }
    static Big value(Value x) { return x.value(); }
    static U signature(Big x, Big u) { return tag(x,u); }
};

struct Wide {
    using Value = Big;
    static constexpr U radius = 4;
    const Position& p;
    const W inv;

    // R = 2^87. The first cancellation uses 64 low bits. The remaining
    // 23 bits see q == 1, so the second multiplier needs only a negation.
    Big multiply(Big x, Big y) const {
        const W x0 = W(x), y0 = W(y), x1 = W(x>>64), y1 = W(y>>64);
        const W low = x0*y0;
        const W m = (W(0)-low)*inv;
        const Big high = (Big(x0)*y0>>64) + (Big(m)*W(p.q)>>64) + (low!=0);
        const Big z = high + Big(x0)*y1 + Big(x1)*y0 + (Big(x1)*y1<<64) + Big(m)*(p.q>>64);
        const W tail = (W(0)-W(z)) & ((1u<<23)-1);
        return (z + tail*p.q)>>23;
    }

    Big convert_seed(Big x) const { return multiply(x,p.scale.value()); }
    Big square(Big x) const { return multiply(x,x); }
    static Big finish(Big x) { return x; }
    static Big value(Big x) { return x; }
    static U signature(Big x, Big u) { return U((x*u)>>96); }
};

Big canonical(Big x, Big q) {
    return x>=q ? x-q : x;
}

template<class Arithmetic>
auto ladder(const Arithmetic& op, Big seed, U squares) {
    auto x = op.convert_seed(seed);
    for (U i=0; i<squares; ++i) x = op.square(x);
    return op.finish(x);
}

template<class Arithmetic, U Scale>
void marked_seeds(const Arithmetic& op, typename Arithmetic::Value* node) {
    static_assert(Scale==4 || Scale==20);
    // 2^8 squared 19 times gives 4^N. The usual 20th square gives 2^(4N).
    auto factor = ladder(op,Big(1)<<8,19);
    node[0] = op.finish(op.square(factor));
    U first = 1;
    if constexpr (Scale==20) {
        const Big fifth = fourth(5);
        const auto five = ladder(op,fifth*fifth,18);
        factor = op.multiply(factor,five);
        node[1] = op.finish(op.square(op.square(five)));
        first = 2;
    }
    node[shared_scale::twist_slot] = factor;
    for (U i=first; i<seeds; ++i) {
        const Big base = fourth(shared_scale::graph.prime[i]);
        node[i] = ladder(op,base*base,20);
    }
}

template<bool Audit, U Scale, bool Marked, class Arithmetic, U Products, U Extra>
void join_axes(W t, Report& report, bool sample, const Plan<Products,Extra>& plan,
               const Arithmetic& op, Big inv) {
    static_assert(Extra==U(Marked));
    const Position& p = op.p;
    using Value = typename Arithmetic::Value;
    Value node[seeds+left+Extra+Products];
    if constexpr (Marked) {
        marked_seeds<Arithmetic,Scale>(op,node);
    } else {
        for (U i=0; i<seeds; ++i) {
            const Big base = fourth(plan.prime[i]);
            node[i] = ladder(op,base*base,20);
        }
    }
    invert_axis(op,t,node);
    for (U i=0; i<Products; ++i) {
        const Pair pair = plan.products[i];
        node[seeds+left+Extra+i] = op.multiply(node[pair.i],node[pair.j]);
    }
    Big transformed[transforms];
    Value scale;
    if constexpr (!Marked) scale = ladder(op,fourth(fourth(Scale)),17);
    for (U i=0; i<transforms; ++i) {
        Value a = node[plan.operand[i]];
        if constexpr (!Marked) {
            if (i>=left_transforms) a = op.multiply(a,scale);
        }
        transformed[i] = inv*op.value(a);
    }

    Table table;
    table.clear();
    for (U i=0; i<2*count; ++i) {
        const Pair term = plan.terminals[i];
        const Big raw = op.value(node[term.j]), u = transformed[term.i];
        const U r = op.signature(raw,u);
        if constexpr (Audit) {
            if (sample) {
                const Big other = p.q*u;
                require(raw<2*p.q && other<2*p.q, "lazy range");
                const Big a = p.multiply(Digits(canonical(raw,p.q)),Digits(canonical(other,p.q))).value();
                report.sample = digest(report.sample, i<count || !a ? a : p.q-a);
            }
        }
        if (i<count) {
            table.insert(r,i);
            continue;
        }
        const U col = i-count;
        require(table.probe<Arithmetic::radius>(0u-r,[&](U row) {
            ++report.out.checks;
            if (confirm(p,Scale*fourth(plan.x[row]),fourth(plan.y[col]))) {
                require(report.out.hits<capacity,"overflow");
                records[report.out.hits++] = {t,row,col};
            }
        }), "chain");
    }
}

template<bool Audit, U Scale>
void run_arm(W t, Report& report, bool sample, U arm) {
    if (arm==1) {
        twist<Audit,Scale>(t,report,sample);
        return;
    }
    const Position p(4*t);
    const Big inv = fingerprint::inverse128(p.q);
    if (arm==2)
        join_axes<Audit,Scale,true>(t,report,sample,shared_scale::graph,Canonical{p},inv);
    else if (arm==3)
        join_axes<Audit,Scale,true>(t,report,sample,shared_scale::graph,Wide{p,W(inv)},inv);
    else
        join_axes<Audit,Scale,false>(t,report,sample,graph,Wide{p,W(inv)},inv);
}

void load_plans() {
    graph.read();
    shared_scale::graph.read();
    const auto& marked = shared_scale::graph;
    require(std::equal(graph.x,graph.x+count,marked.x) && std::equal(graph.y,graph.y+count,marked.y)
            && std::equal(graph.prime,graph.prime+seeds,marked.prime), "axis mismatch");
    require(marked.prime[0]==2 && marked.prime[1]==5,"special seed order");
}

void arithmetic_checks() {
    boundaries<4>();
    W state = 2026122309;
    auto draw = [&]() {
        state = state*6364136223846793005ULL + 1442695040888963407ULL;
        return state;
    };
    const Big radix = Big(1)<<87;
    for (U bits=33; bits<=85; ++bits) {
        const W span = W(1)<<(bits-25);
        for (W t : {span, span+(draw()&(span-1)), 2*span-1}) {
            const Position p(4*t);
            const Big q = p.q, inv = fingerprint::inverse128(q);
            const Wide op{p,W(inv)};
            require(q*inv==1, "inverse word");
            auto check = [&](Big x, Big y) {
                const Big z = op.multiply(x,y);
                const Big ref = p.multiply(Digits(x%q),Digits(y%q)).value();
                require(z<2*q && canonical(z,q)==ref, "wide arithmetic");
            };
            for (Big x : {Big(0), Big(1), q-1, q, q+1, 2*q-1, (Big(1)<<64)%(2*q)}) {
                for (Big y : {Big(0), Big(1), q-1, q, q+1, 2*q-1}) check(x,y);
            }
            check(radix-1,p.scale.value());
            for (U i=0; i<256; ++i) {
                const W a = draw(), b = draw(), c = draw(), d = draw();
                const Big x = ((Big(a)<<64)|b)%(2*q);
                const Big y = ((Big(c)<<64)|d)%(2*q);
                check(x,y);
                check(x,x);
                // Force an exact match with noncanonical operands on either side.
                const Big opposite = 2*q-y;
                if (!y) continue;
                const U first = Wide::signature(x,y*inv);
                const U last = 0u-Wide::signature(x,opposite*inv);
                require(last-first<=1 && last-(first&~3u)<=4,"wide match");
            }
        }
    }
}
