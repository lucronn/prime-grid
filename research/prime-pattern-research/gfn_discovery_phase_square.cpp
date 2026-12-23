// Full-length prime-test square for signed and wrapping register schedules.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <gfn_pair_transform.cuh>

namespace {
using oriented::I;
using oriented::Root;
using oriented::S;
using oriented::U;
using std::vector;
constexpr int depth = 18, m = 1 << depth, n = 8*m;
constexpr I radix = I(1) << 32, limit = radix/2;
constexpr int terminal_max = 3*(1 << 29)-1;
static_assert(n == oriented::n && pair_transform::fields == 11);

int reversed(int v, int count) {
    int result = 0;
    while (count--) {
        result = 2*result + v%2;
        v /= 2;
    }
    return result;
}

vector<int> witness() {
    std::string label;
    vector<int> phases;
    for (int k=4; k<=9; ++k) {
        int levels, even, odd, total, full;
        std::cin >> label >> levels >> label >> even >> label >> odd
                 >> label >> total >> label >> full;
        assert(std::cin && levels == k && even+odd == total && full == k*(1 << (k-1)));
        if (k == 9) assert(total == 2141);
        phases.resize((k-1)*(1 << (k-1)));
        for (int& z : phases) {
            std::cin >> z;
            assert(std::cin && z >= 0 && z < m);
        }
    }
    return phases;
}

struct Gate { int a, b; };

// Lift the saved schedule to every physical subtransform, preserving signs.
int phase(const vector<int>& phases, int level, int group, int offset) {
    const int d = level%9;
    if (phases.empty() || d == 8) return 0;
    const int t = level < 9 ? offset/512 : offset;
    const int h = group% (1 << d);
    const int z = phases[256*d + h*(256 >> d) + t];
    const int a = (t-z) & 1023;
    assert(a < 512);
    const int b = (z-t+a)/1024;
    if (level < 9) return (512*(t-a+2*b)) & (m-1);
    const int odd = 1+2*reversed(group >> d, 9);
    return (odd*(t-a)+1024*b) & (m-1);
}

bool weighted(int exponent) { return (exponent & (m-1)) != 0; }

vector<Gate> network(const vector<int>& phases) {
    vector<int> prev(m), seen(m,-1);
    vector<Gate> gates;
    gates.reserve(depth*m/2);
    int distinct = 0;
    for (int half=0; half<2; ++half) {
        std::array<std::array<int,3>,512> counts{};
        for (int level=half*9; level<(half+1)*9; ++level) {
            const int stride = m >> (level+1);
            for (int g=0; g<(1 << level); ++g) {
                const int exponent = stride*(1+2*reversed(g,level));
                for (int t=0; t<stride; ++t) {
                    const int i = 2*g*stride+t, j = i+stride;
                    const int z = phase(phases,level,g,t);
                    const int a = (z-prev[i]) & (2*m-1);
                    const int b = (z+exponent-prev[j]) & (2*m-1);
                    const int block = half ? g >> (level-9) : t%512;
                    ++counts[block][weighted(a)+weighted(b)];
                    for (int root : {a%m,b%m}) {
                        if (root && seen[root] != level) {
                            seen[root] = level;
                            ++distinct;
                        }
                    }
                    gates.push_back({a,b});
                    prev[i] = prev[j] = z;
                }
            }
        }
        for (int z : prev) assert(z == 0);
        for (auto c : counts) {
            assert(c == counts[0] && c[0]+c[1]+c[2] == 2304);
            assert(c[1]+2*c[2] == (phases.empty() ? 2304 : 2141));
        }
        std::cout << " block " << half << " gates";
        for (int k : counts[0]) std::cout << ' ' << k;
    }
    std::cout << " stage-distinct roots " << distinct << '\n';
    return gates;
}

struct Field {
    S q, scale, expected, raw, sibling, exit_max;
    vector<Root> roots;

    void prepare() {
        const U u = dither_ntt::detail::root_of_order(2*m,q);
        I w = 1;
        roots.resize(2*m);
        for (Root& root : roots) {
            root = oriented::encode(U(w),q);
            w = w*u%q;
        }
        assert(w == 1 && roots[m].value == -1);
    }
};

// For D(x) = x*w - q*round(x*t/2^32), isolate the rounding term and
// use the actual residual of the encoded reciprocal for the other term.
S bound(S radius, Root w, S q) {
    // At a half-way point the two signs see both adjacent quotients.
    // Both slopes are one, so the occupied bin endpoints suffice.
    if (w.value == 1) {
        assert(w.quotient == 4);
        constexpr I half = radix/8;
        if (radius < half) return radius;
        I peak = std::max({half,q-half,std::min<I>(radius,3*half)-q});
        if (radius >= 3*half) peak = std::max({peak,2*I(q)-3*half,radius-2*I(q)});
        return S(peak);
    }
    const I err = std::abs(radix*w.value-I(q)*w.quotient);
    assert(err <= q/2);
    return S((limit*q+radius*err)/radix);
}

struct Arm {
    Root root;
    bool paid, fold = false;
    S radius;

    void weigh(S q) {
        if (paid) radius = bound(radius,root,q);
    }
    void normalize(const Field& f) {
        assert(!fold);
        fold = true;
        radius = bound(radius,f.roots[0],f.q);
    }
    S apply(S x, S q) const {
        if (paid) return oriented::times(x,root,q);
        return root.value == 1 ? x : -x;
    }
};

// In a forward gate only unweighted arms need extra rounding. In an
// inverse gate both inputs are available to round before the sum.
void fit(Arm& a, Arm& b, const Field& f, bool inverse) {
    if (I(a.radius)+b.radius < limit) return;
    Arm* first = &a;
    Arm* second = &b;
    if ((!inverse && a.paid) || ((inverse || !b.paid) && b.radius > a.radius))
        std::swap(first,second);
    assert(inverse || !first->paid);
    first->normalize(f);
    if (I(a.radius)+b.radius >= limit) {
        assert(inverse || !second->paid);
        second->normalize(f);
    }
    assert(I(a.radius)+b.radius < limit);
}

struct Work {
    I products = 0, folds = 0, extra = 0;
    I price() const { return 3*products+2*(folds+extra); }
    void report(const char* label) const {
        std::cout << label << " products " << products << " internal " << folds
                  << " boundary " << extra << " price " << price() << '\n';
    }
};

struct Counts {
    Work scalar, packed;
    int weights = 0, folds = 0, ends = 0;

    // Four consecutive outer pairs, eight inner coefficients per pair.
    void add(int pair, int w, int c, int e) {
        scalar.products += 8*w;
        scalar.folds += 8*c;
        scalar.extra += 8*e;
        weights = std::max(weights,w);
        folds = std::max(folds,c);
        ends = std::max(ends,e);
        if (pair%4 == 3) {
            packed.products += 32*weights;
            packed.folds += 32*folds;
            packed.extra += 32*ends;
            weights = folds = ends = 0;
        }
    }
};

// The 16 registers at a lane keep the same owner across a run until
// the exchange or shared-memory transpose. Reordering registers, signs
// and operations within a lane is free here. Track one of each eight
// identical lanes, except at the final split where one lane holds all
// eight pairs between sibling octets.
int owner(int level, int i) {
    using pair_transform::detail::column_lane;
    using pair_transform::detail::outer_lane;
    const int row = i/512, pos = i%512;
    if (level < 9) {
        const int copy = pos%2;
        const int base = (pos/2)*64;
        if (level == 0) return base+column_lane(16*(row%32)+8*copy)/8;
        if (level < 5) return base+column_lane(256*(row/256)+16*(row%16)+8*copy)/8;
        return base+2*(row/16)+copy;
    }
    if (level < 13) return row*32+outer_lane(8*(pos%32))/8;
    if (level < 17) return row*32+2*(pos/32)+pos%2;
    return i/2;
}

struct Lane {
    int pairs = 0, products = 0, price = 0, run_products = 0, accumulated = 0;
};

struct Layout {
    vector<Lane> lanes = vector<Lane>(m/2);
    I product_slots = 0, run_slots = 0, layer_price = 0, run_price = 0;

    void add(int level, int i, int w, int corrections) {
        Lane& lane = lanes[owner(level,i)];
        const int copies = level == 17 ? 8 : 1;
        lane.pairs += copies;
        lane.products += copies*w;
        lane.price += copies*(3*w+2*corrections);
    }

    void finish(int level, bool inverse) {
        const bool end = inverse ? (level == 0 || level%4 == 1)
                                 : (level%4 == 0 || level == 17);
        const int width = level == 17 ? 32 : 4;
        for (int warp=0; warp<m/64; ++warp) {
            int roots = 0, run_roots = 0, stage = 0, run = 0;
            for (int i=0; i<width; ++i) {
                Lane& lane = lanes[warp*width+i];
                assert(lane.pairs == 8);
                lane.accumulated += lane.price;
                lane.run_products += lane.products;
                roots = std::max(roots,lane.products);
                run_roots = std::max(run_roots,lane.run_products);
                stage = std::max(stage,lane.price);
                run = std::max(run,lane.accumulated);
                lane.pairs = lane.products = lane.price = 0;
                if (end) lane.accumulated = lane.run_products = 0;
            }
            product_slots += roots;
            layer_price += stage;
            if (end) {
                run_price += run;
                run_slots += run_roots;
            }
        }
    }
};

void layers(const Field& f, const vector<Gate>& gates, vector<S>& data,
            vector<S>& radius, bool inverse, Counts& counts, Layout& layout) {
    for (int step=0; step<depth; ++step) {
        const int level = inverse ? depth-1-step : step;
        const int stride = m >> (level+1);
        for (int pair=0; pair<m/2; ++pair) {
            const int i = 2*pair-pair%stride, j = i+stride;
            const Gate& gate = gates[level*(m/2)+pair];
            const auto arm = [&](int exponent, S r) {
                const int e = inverse ? (-exponent & (2*m-1)) : exponent;
                return Arm{f.roots[e],weighted(e),false,r};
            };
            Arm a = arm(gate.a,radius[i]), b = arm(gate.b,radius[j]);
            if (!inverse) {
                a.weigh(f.q);
                b.weigh(f.q);
            }
            fit(a,b,f,inverse);
            a.radius = b.radius = a.radius+b.radius;
            if (inverse) {
                a.weigh(f.q);
                b.weigh(f.q);
            }
            const int cap = inverse ? f.exit_max : terminal_max;
            const bool end_a = step == depth-1 && a.radius > cap;
            const bool end_b = step == depth-1 && b.radius > cap;
            radius[i] = end_a ? bound(a.radius,f.roots[0],f.q) : a.radius;
            radius[j] = end_b ? bound(b.radius,f.roots[0],f.q) : b.radius;
            if (step == depth-1) assert(std::max(radius[i],radius[j]) <= cap);
            counts.add(pair,a.paid+b.paid,a.fold+b.fold,end_a+end_b);
            layout.add(level,i,a.paid+b.paid,a.fold+b.fold+end_a+end_b);
            for (int lane=0; lane<8; ++lane) {
                S x = data[8*i+lane], y = data[8*j+lane];
                if (a.fold) x = oriented::times(x,f.roots[0],f.q);
                if (b.fold) y = oriented::times(y,f.roots[0],f.q);
                if (!inverse) {
                    x = a.apply(x,f.q);
                    y = b.apply(y,f.q);
                }
                S l = x+y, r = x-y;
                if (inverse) {
                    l = a.apply(l,f.q);
                    r = b.apply(r,f.q);
                }
                if (end_a) l = oriented::times(l,f.roots[0],f.q);
                if (end_b) r = oriented::times(r,f.roots[0],f.q);
                assert(std::abs(l) <= radius[i] && std::abs(r) <= radius[j]);
                data[8*i+lane] = l;
                data[8*j+lane] = r;
            }
        }
        layout.finish(level,inverse);
    }
}

// A natural right-hand product with an offset-dependent correction decision.
// Each row of the mask is reused across all frequency groups at that depth.
void forward_offsets(const Field& f, const vector<Gate>& gates, const std::string& mask,
                     vector<S>& data, vector<S>& radius, Counts& counts, Layout& layout) {
    const I q = f.q, quarter = radix/4;
    const I pad = std::max(q-quarter,2*(quarter-q));
    int start = 0;
    for (int level=0; level<depth; ++level) {
        const int stride = m >> (level+1);
        for (int pair=0; pair<m/2; ++pair) {
            const int offset = pair%stride;
            const int i = 2*pair-offset, j = i+stride;
            const Gate& gate = gates[level*(m/2)+pair];
            assert(gate.a == 0 && weighted(gate.b));
            const bool fold = mask[start+offset] == '1';
            const I error = I(radius[j])*(q/2);
            const I next = fold ? q+pad+(error+radix-1)/radix
                                : radius[i]+(q*limit+error)/radix;
            assert(next < limit && (level+1 != depth || next <= terminal_max));
            radius[i] = radius[j] = S(next);
            counts.add(pair,1,fold,0);
            layout.add(level,i,1,fold);
            for (int lane=0; lane<8; ++lane) {
                S& x = data[8*i+lane];
                S& y = data[8*j+lane];
                pair_transform::detail::split(x,y,f.roots[gate.b],f.q,-f.q,false,!fold);
                assert(std::abs(x) <= next && std::abs(y) <= next);
            }
        }
        layout.finish(level,false);
        start += stride;
    }
    assert(start == int(mask.size()));
}

// A wrapping word represents R*a/q modulo R. Only the deepest roots use
// a one-word table. Their reconstructed limb may differ by one unit.
struct TorusMultiplier {
    S hi, lo;

    S operator()(S y) const {
        return S(U(y)*U(hi)+U(oriented::rounded_high(y,lo)));
    }
};

TorusMultiplier torus_constant(Root w, S q) {
    const I residual = radix*w.value-I(q)*w.quotient;
    assert(std::abs(residual) <= q/2);
    const S magnitude = S((radix*std::abs(residual)+q/2)/q);
    return {w.quotient,residual < 0 ? -magnitude : magnitude};
}

void torus_layers(const Field& f, vector<S>& data, bool inverse) {
    const S q = f.q;
    const TorusMultiplier unit = torus_constant(f.roots[0],q);
    auto decode = [q](S x) { return oriented::rounded_high(x,q); };
    auto refresh = [q,unit](S x) {
        const S low = S(U(q)*U(x));
        const S correction = oriented::rounded_high(-unit.hi,low);
        return S(U(x)+U(correction));
    };
    for (int step=0; step<depth; ++step) {
        const int d = inverse ? depth-1-step : step;
        const bool deep = d == depth-1;
        const int half = n >> (d+1);
        for (int group=0; group<(1<<d); ++group) {
            const int power = (m >> (d+1))*(1+2*reversed(group,d));
            const bool reverse = group&2;
            const bool swap = !deep && (group&1);
            const bool reciprocal = inverse ? !swap : reverse;
            const Root root = f.roots[reciprocal ? 2*m-power : power];
            TorusMultiplier weight = torus_constant(root,q);
            if (deep) {
                const S residue = S(U(-q)*U(root.quotient));
                const S recovered = unit(residue);
                assert(std::abs(I(recovered)-weight.lo) <= 1);
                weight.lo = recovered;
            }
            S* row = data.data()+2*group*half;
            for (int i=0; i<half; ++i) {
                S& a = row[i];
                S& b = row[i+half];
                if (!inverse) {
                    S x = reverse ? b : a;
                    S y = reverse ? a : b;
                    if (d == 0) x = unit(x);
                    else if (!(d&1)) x = refresh(x);
                    y = weight(d == 0 ? y : decode(y));
                    a = S(U(x)+U(y));
                    b = S(U(x)-U(y));
                    if (deep) {
                        a = decode(a);
                        b = decode(b);
                        assert(std::abs(a) <= q/2 && std::abs(b) <= q/2);
                    }
                    continue;
                }
                if (deep) {
                    assert(std::abs(I(a))+std::abs(I(b)) < limit);
                } else if (d&1) {
                    // The even predecessor puts its plain output on the
                    // left half, the odd predecessor on the right half.
                    if (i < half/2) a = refresh(a);
                    else b = refresh(b);
                }
                const S sum = S(U(a)+U(b)), difference = S(U(a)-U(b));
                if (d == 0) {
                    a = decode(sum);
                    b = oriented::times(decode(difference),root,q);
                    assert(std::abs(I(a)) <= f.exit_max && std::abs(I(b)) <= f.exit_max);
                } else {
                    const S plain = deep ? unit(sum) : sum;
                    const S product = weight(deep ? difference : decode(difference));
                    a = swap ? product : plain;
                    b = swap ? plain : product;
                }
            }
        }
    }
}

void terminal(const Field& f, vector<S>& data, vector<S>& radius) {
    for (int i=0; i<m; i+=2) {
        const Root root = f.roots[1+2*reversed(i,depth)];
        S* x = data.data()+8*i;
        pair_transform::detail::square8<false>(x,root,f.q,-f.q);
        pair_transform::detail::square8<true>(x+8,root,f.q,-f.q);
        radius[i] = f.raw;
        radius[i+1] = f.sibling;
        for (int j=0; j<16; ++j) assert(std::abs(x[j]) <= radius[i+j/8]);
    }
}

// Closed-form coefficients of (sum 17^i X^i + sparse perturbation)^2
// modulo X^n+1. No transform or root table enters this oracle.
void replay(const Field& f, const vector<Gate>& gates, Counts& forward, Counts& inverse,
            Layout& layout, const std::string& mask, bool torus) {
    vector<S> geometric(n), data(n), radius(m,f.q);
    I power = 1;
    const I q = f.q;
    const int positions[] = {0,17,n-1};
    const I delta[] = {3,11,29};
    std::mt19937 rng(20261221);
    for (int i=0; i<n; ++i) {
        geometric[i] = S(power);
        power = power*17%q;
        I x = geometric[i];
        for (int k=0; k<3; ++k) if (positions[k] == i) x += delta[k];
        data[i] = S(x*f.scale%q - ((rng()&1) ? q : 0));
    }
    if (torus) torus_layers(f,data,false);
    else if (mask.empty()) layers(f,gates,data,radius,false,forward,layout);
    else forward_offsets(f,gates,mask,data,radius,forward,layout);
    terminal(f,data,radius);
    if (torus) torus_layers(f,data,true);
    else layers(f,gates,data,radius,true,inverse,layout);
    int wrong_scale = 0, wrong_wrap = 0;
    for (int i=0; i<n; ++i) {
        I plain = I(i+1)*geometric[i]%q;
        I wrap = I(n-1-i)*power%q*geometric[i]%q;
        for (int k=0; k<3; ++k) {
            const int at = i-positions[k];
            (at < 0 ? wrap : plain) += 2*delta[k]*geometric[(at+n)%n];
            for (int j=0; j<3; ++j) {
                const int p = positions[k]+positions[j];
                if (p%n == i) (p < n ? plain : wrap) += delta[k]*delta[j];
            }
        }
        const I coefficient = (plain-wrap)%q;
        assert((coefficient*f.expected-data[i])%q == 0);
        wrong_scale += (coefficient*(f.expected+1)-data[i])%q != 0;
        wrong_wrap += ((plain+wrap)%q*f.expected-data[i])%q != 0;
    }
    assert(wrong_scale > n/2 && wrong_wrap > n/2);
}
} // namespace

int main(int argc, char** argv) {
    const bool torus = argc == 2 && std::string(argv[1]) == "--torus";
    assert(argc == 1 || torus || (argc == 2 && std::string(argv[1]) == "--forward-folds"));
    std::array<Field,11> fields;
    for (int j=0; j<11; ++j) {
        Field& f = fields[j];
        std::cin >> f.q >> f.scale >> f.expected >> f.raw >> f.sibling >> f.exit_max;
        assert(std::cin && U(f.q) == oriented::primes[j]);
    }
    std::string mask;
    if (argc == 2 && !torus) {
        std::cin >> mask;
        assert(mask.size() == m-1 && mask.find_first_not_of("01") == std::string::npos);
    }
    for (const std::string name : {"natural","searched","polished"}) {
        std::cout << (torus ? "torus" : name);
        vector<Gate> gates;
        if (!torus) gates = network(name == "natural" ? vector<int>{} : witness());
        Counts forward, inverse;
        Layout layout;
        for (Field& f : fields) {
            f.prepare();
            replay(f,gates,forward,inverse,layout,mask,torus);
            f.roots = vector<Root>();
        }
        if (torus) {
            std::cout << " verified " << 11*n << " scale and wrap controls 22\n";
            break;
        }
        assert(32*layout.run_price >= forward.scalar.price()+inverse.scalar.price());
        assert(layout.layer_price >= layout.run_price);
        std::cout << "warp product slots " << layout.product_slots
                  << " run slots " << layout.run_slots
                  << " layer price " << layout.layer_price
                  << " run price " << layout.run_price << '\n';
        for (const Counts& c : {forward,inverse}) {
            c.scalar.report("scalar");
            c.packed.report("packed");
        }
        std::cout << "verified " << 11*n << " scale and wrap controls 22"
                  << " scalar " << forward.scalar.price()+inverse.scalar.price()
                  << " packed " << forward.packed.price()+inverse.packed.price() << std::endl;
        if (!mask.empty()) break;
    }
}
