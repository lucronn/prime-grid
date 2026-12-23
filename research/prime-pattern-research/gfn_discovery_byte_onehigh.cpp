// One raw byte sum receives a modular correction. Bound the remaining
// integer range before committing to a physical prime-test decoder.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif

namespace {
using Int = std::int64_t;
constexpr int digits = 256;
constexpr int radius = 128;
constexpr std::array<Int, 6> factors{2105, 2102, 2097, 2090, 2084, 2081};
constexpr std::array<int, 5> top_width{0, 15, 31, 63, 127};

Int power(Int a, Int n, Int q) {
    Int result = 1;
    while (n > 0) {
        if (n & 1) result = result*a % q;
        a = a*a % q;
        n >>= 1;
    }
    return result;
}

Int root16(Int q) {
    for (Int n = 2; n < q; ++n) {
        const Int w = power(n, (q-1)/16, q);
        if (power(w, 8, q) == q-1) return w;
    }
    std::abort();
}

Int distance(Int val, Int q) {
    const Int r = std::abs(val % q);
    return std::min(r, q-r);
}

// For a fixed target z and weight W select the best signed byte c.
Int direct(Int z, Int q, int limit, Int w) {
    Int best = q;
    for (int c = -limit; c <= limit; ++c)
        best = std::min(best, distance(z-c*w, q));
    return best;
}

struct Piece {
    Int start, slope, offset;
    Int at(Int x) const { return slope*x+offset; }
};
using Envelope = std::vector<Piece>;

void append(Envelope& out, Int x, const Piece& line) {
    if (!out.empty() && out.back().slope == line.slope && out.back().offset == line.offset) return;
    assert(out.empty() || out.back().start < x);
    out.push_back({x, line.slope, line.offset});
}

// Merge two integer-domain lower envelopes. Two affine pieces can
// exchange their order only once on their common inclusive interval.
Envelope lower(const Envelope& left, const Envelope& right, Int last) {
    Envelope out;
    out.reserve(left.size()+right.size());
    size_t i = 0, j = 0;
    while (i < left.size() && j < right.size()) {
        Piece a = left[i], b = right[j];
        const Int l = i+1 < left.size() ? left[i+1].start : last+1;
        const Int r = j+1 < right.size() ? right[j+1].start : last+1;
        const Int lo = std::max(a.start, b.start), hi = std::min(l, r)-1;
        assert(lo <= hi);
        if (a.at(lo) > b.at(lo)) std::swap(a, b);
        if (a.at(hi) <= b.at(hi)) {
            append(out, lo, a);
        } else if (a.at(lo) == b.at(lo)) {
            append(out, lo, b);
        } else {
            const Int divisor = a.slope-b.slope;
            assert(divisor > 0 && b.offset > a.offset);
            const Int first = (b.offset-a.offset+divisor-1)/divisor;
            assert(lo < first && first <= hi);
            append(out, lo, a);
            append(out, first, b);
        }
        if (l <= r) ++i;
        if (r <= l) ++j;
    }
    assert(i == left.size() && j == right.size());
    return out;
}

// A branch is |cW-t|. For W in [0, floor(q/2)] and c positive,
// include both signs via t = kq ± z. Terms farther than the constant
// z throughout the domain can be discarded.
struct Branch { Int c, t; };

Envelope build(const std::vector<Branch>& branches, size_t begin, size_t end, Int last) {
    if (end == begin+1) {
        auto [c,t] = branches[begin];
        Envelope result{{0, -c, t}};
        if (c && t <= c*last) result.push_back({(t+c-1)/c, c, -t});
        return result;
    }
    const size_t mid = begin+(end-begin)/2;
    return lower(build(branches, begin, mid, last), build(branches, mid, end, last), last);
}

Envelope envelope(Int target, Int q, int limit) {
    const Int z = distance(target, q), last = q/2;
    if (z == 0) return {{0,0,0}};
    std::vector<Branch> branches{{0,z}};
    for (int c = 1; c <= limit; ++c) {
        for (int k = 0; k <= (c+1)/2; ++k) {
            for (Int t : {k*q-z, k*q+z}) {
                if (t > 0 && t <= c*last+z) branches.push_back({c,t});
            }
        }
    }
    return build(branches, 0, branches.size(), last);
}

struct Event {
    int start, exponent;
    bool top;
    Int slope_delta, offset_delta;
};

void add_events(std::vector<Event>& events, const Envelope& curve, int e, bool top) {
    Int slope = 0, offset = 0;
    for (auto p : curve) {
        events.push_back({int(p.start), e, top, p.slope-slope, p.offset-offset});
        slope = p.slope;
        offset = p.offset;
    }
}

using Counts = std::array<int,8>;
struct Profile { const char* name; Counts count; };
// Powers of rho up to sign in the staged matrices. The inverse profiles
// for rows 4,5,6,7 repeat rows 2,3,0,1 respectively.
constexpr std::array<Profile,5> profiles{{
    {"forward", {1,1,1,1,1,1,1,1}},
    {"inv0",    {2,0,0,0,0,4,2,0}},
    {"inv1",    {0,4,2,0,2,0,0,0}},
    {"inv2",    {2,0,0,2,0,0,2,2}},
    {"inv3",    {0,0,2,2,2,0,0,2}},
}};

struct Minimum {
    Int value = std::numeric_limits<Int>::max();
    Int w = -1;
};
using Minima = std::array<Minimum, top_width.size()>;

// Sum the piecewise affine functions by sweeping their breakpoints.
// A minimum lies at the first or last integer of a common piece.
Minima minimize(const std::vector<Event>& events, const Counts& count, Int last) {
    Minima best{};
    std::array<Int,2> slope{}, offset{};
    auto consider = [&](Int w) {
        const Int low = digits-1;
        const Int fixed = low*(slope[0]*w+offset[0]);
        const Int high = slope[1]*w+offset[1];
        for (size_t j = 0; j < top_width.size(); ++j) {
            const Int value = fixed+top_width[j]*high;
            if (value < best[j].value) best[j] = {value,w};
        }
    };
    for (size_t i = 0; i < events.size();) {
        const int x = events[i].start;
        if (x > 0) consider(x-1);
        do {
            const Event& event = events[i++];
            slope[event.top] += count[event.exponent]*event.slope_delta;
            offset[event.top] += count[event.exponent]*event.offset_delta;
        } while (i < events.size() && events[i].start == x);
        consider(x);
    }
    consider(last);
    return best;
}

Int direct_range(Int w, Int q, Int rho, const Counts& count, int top, int limit) {
    Int result = 0;
    for (int e = 0; e < 8; ++e) {
        Int z = power(rho,e,q);
        for (int j = 0; j < 4; ++j) {
            result += count[e]*(j == 3 ? top : digits-1)*direct(z,q,limit,w);
            z = z*digits % q;
        }
    }
    return result;
}

struct Cap {
    Int required = 0;
    int steps = 0, paths = 0;
    Int gap_sum = 0;
};

// At an extremal corner of L, vary a low byte inward by 0..n.
// Its residues visit translates/reflections of these points. The
// largest gap bounds how far Y can stay from the upper/lower cap.
Int largest_gap(Int z, Int q, int n) {
    std::array<Int, digits+1> orbit{};
    for (int i = 1; i <= n; ++i) orbit[i] = i*z % q;
    std::sort(orbit.begin(), orbit.begin()+n+1);
    orbit[n+1] = q;
    Int gap = 0;
    for (int i = 0; i <= n; ++i) gap = std::max(gap, orbit[i+1]-orbit[i]);
    return gap;
}

using Paths = std::vector<std::vector<Int>>;
Paths path_gaps(Int q, Int rho, const Counts& count) {
    Paths paths(digits);
    for (int e = 0; e < 8; ++e) {
        if (!count[e]) continue;
        Int z = power(rho,e,q);
        for (int j = 0; j < 3; ++j) {
            for (int n = 0; n < digits; ++n)
                paths[n].insert(paths[n].end(), count[e], largest_gap(z,q,n));
            z = z*digits % q;
        }
    }
    for (auto& list : paths) std::sort(list.begin(), list.end());
    return paths;
}

Cap required(Int q, Int error, Int range, const Paths& paths) {
    Cap best;
    for (int n = 0; n < digits; ++n) {
        Int gap = 0;
        for (int h = 1; h <= int(paths[n].size()); ++h) {
            gap += paths[n][h-1];
            const Int scale = (digits-1)*h;
            if (scale <= 2*n) continue;
            // Average the bounds from h distinct byte paths. Their
            // absolute coefficients sum to at most range(L)/255.
            const Int numerator = (scale-2*n)*range+scale*(q-2*error)-2*(digits-1)*gap;
            if (numerator <= 0) continue;
            const Int cap = (numerator+2*scale-1)/(2*scale);
            if (cap > best.required) best = {cap,n,h,gap};
        }
    }
    return best;
}

std::vector<Event> all_events(Int q, Int rho, int limit) {
    std::vector<Event> events;
    for (int e = 0; e < 8; ++e) {
        Int z = power(rho,e,q);
        for (int j = 0; j < 4; ++j) {
            add_events(events, envelope(z,q,limit), e, j == 3);
            z = z*digits % q;
        }
    }
    std::sort(events.begin(), events.end(),
              [](const Event& a, const Event& b) { return a.start < b.start; });
    return events;
}

void self_test() {
    Int cases = 0, checks = 0, zero = 0;
    for (Int q : {17, 97, 257, 593}) {
        const Int rho = root16(q);
        assert(power(rho,8,q) == q-1);
        for (int limit : {1,3,11}) {
            for (Int z = 0; z <= q/2; ++z) {
                const auto curve = envelope(z,q,limit);
                size_t current = 0;
                for (Int w = 0; w <= q/2; ++w) {
                    if (current+1 < curve.size() && curve[current+1].start == w) ++current;
                    assert(curve[current].at(w) == direct(z,q,limit,w));
                    ++checks;
                }
            }
            const auto events = all_events(q,rho,limit);
            for (const auto& profile : profiles) {
                const auto results = minimize(events, profile.count, q/2);
                for (size_t j = 0; j < results.size(); ++j) {
                    Minimum check;
                    for (Int w = 0; w < q; ++w) {
                        const Int score = direct_range(w,q,rho,profile.count,top_width[j],limit);
                        if (score < check.value) check = {score,w};
                    }
                    assert(results[j].value == check.value && results[j].w == check.w);
                    ++cases;
                    zero += check.value == 0;
                }
            }
        }
    }
    assert(zero > 0 && zero < cases);
    std::cout << "direct distances " << checks << " range minima " << cases
              << " zero-range controls " << zero << '\n';
}

void experiment() {
    for (Int k : factors) {
        const Int q = 1+(k << 19), rho = root16(q);
        const Int error = (q+999)/1000;
        auto events = all_events(q,rho,radius);
        std::cout << "q " << q << " rho " << rho << " pieces " << events.size() << '\n';
        for (const auto& profile : profiles) {
            const auto results = minimize(events, profile.count, q/2);
            const auto paths = path_gaps(q,rho,profile.count);
            for (size_t j = 0; j < results.size(); ++j) {
                const int top = top_width[j];
                const Minimum& row = results[j];
                assert(direct_range(row.w,q,rho,profile.count,top,radius) == row.value);
                const auto cap = required(q,error,row.value,paths);
                std::cout << profile.name << " top " << top << " D " << row.value
                          << " W " << row.w << " cap " << cap.required
                          << " n " << cap.steps << " h " << cap.paths
                          << " gaps " << cap.gap_sum << " ratio " << double(cap.required)/q << '\n';
            }
        }
    }
}
} // namespace

int main() {
    self_test();
    experiment();
}
