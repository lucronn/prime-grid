// Two unshifted rational Pell rows with no coordinate axis, sharing a pivot.
// Input: output_spaces.py --table as argv[1]. Optionally supply the two
// zero-based fields and pivot as argv[2..4] to profile one assignment.
// Alternatively use --control to exchange the restored slot, reverse the
// fields and check every match directly in the original coordinate order.
// Output: five actual multipliers and a zero in the free pivot position,
// followed by a bit mask of the two fields. Reserve one for the free slot.
#define PELL_PRESSURE_LIBRARY
#include "gfn_family_four_sign_pell24_output_pressure.cpp"
#include <string_view>

namespace {
constexpr int budget = limit-1;

int residue(Integer x, int m) {
    int r = int(x%m);
    return r < 0 ? r+m : r;
}

int inverse(int a, int m) {
    int u = residue(a,m), v = m;
    Integer x = 1, y = 0;
    while (v) {
        int q = u/v;
        u -= q*v;
        x -= q*y;
        std::swap(u,v);
        std::swap(x,y);
    }
    assert(u == 1);
    return residue(x,m);
}

// Coordinates are permuted in increasing order of multiplier divisors.
// v[0] is restored last, v[1..2] vary along a line, v[3..4] are fixed.
struct Equation {
    int a,b,c,d;
    int divisor = 0;
    int reciprocal = 0;
    bool reverse = false;

    Equation(const Normal& n, const Normal& weights) :
        a(n[1]*weights[1]), b(n[2]*weights[2]), c(n[3]*weights[3]), d(n[4]*weights[4]) {
        if (std::abs(a) > std::abs(b)) {
            reverse = true;
            std::swap(a,b);
        }
        if (!b) return;
        divisor = std::gcd(a,b);
        if (b < 0) divisor = -divisor;
        a /= divisor;
        b /= divisor;
        reciprocal = inverse(a,b);
    }

    template<class Visit>
    void solve(int fixed3, int fixed4, int room, int width1, int width2, Visit visit) const {
        const int rhs = -c*fixed3-d*fixed4;
        if (!b) {
            if (!rhs) for (int x = 1; x*width1 < room; ++x)
                for (int y = 1; x*width1+y*width2 <= room; ++y) visit(x,y);
            return;
        }
        if (rhs%divisor) return;
        const int target = rhs/divisor;
        if (reverse) std::swap(width1,width2);
        // a*x+b*y=target, gcd(a,b)=1. All positive x in this
        // congruence class are generated once in increasing order.
        const int first = 1+residue(Integer(target)*reciprocal-1,b);
        const int stop = (room-width2)/width1;
        if (first > stop) return;
        int y = (target-a*first)/b;
        if (!a && (y <= 0 || y > room/width2)) return;
        for (int x = first; x <= stop; x += b, y -= a) {
            if (y <= 0 || y > (room-x*width1)/width2) continue;
            if (reverse) visit(y,x);
            else visit(x,y);
        }
    }
};

struct RowSearch {
    Normal weights{};
    std::vector<Equation> tests;

    void init(const Table& table, int f, int h, const Normal& slots, const Normal& widths) {
        Pivot pivot(fields[f],h,slots[0]);
        Target scaled{};
        Integer common = 0;
        for (int i = 0; i < 5; ++i) {
            int j = int(std::find(pivot.slots.begin(),pivot.slots.end(),slots[i])-pivot.slots.begin());
            assert(j < 5 && widths[i]%pivot.step[j] == 0);
            scaled[i] = pivot.weights[j]*widths[i];
            common = std::gcd(common,scaled[i]);
        }
        for (int i = 0; i < 5; ++i) {
            Integer reduced = scaled[i]/common;
            // Each normal entry is at most four. Coordinates and
            // their dot products (including a*first) then fit int32.
            assert(std::abs(reduced)*budget/widths[i] <= 4'000'000);
            weights[i] = int(reduced);
        }
        for (const Pattern& p : table.patterns) tests.emplace_back(p.first,weights);
    }

    template<class Visit>
    void restore(const Pattern& p, const Normal& v, int maximum, Visit visit) const {
        Normal x{};
        for (int i = 1; i < 5; ++i) x[i] = weights[i]*v[i];
        for (const Normal& n : p.seconds) {
            int rhs = -n[1]*x[1]-n[2]*x[2]-n[3]*x[3]-n[4]*x[4];
            int den = n[0]*weights[0];
            if (rhs%den == 0) {
                int value = rhs/den;
                if (value > 0 && value <= maximum) visit(value);
            }
        }
    }
};

struct Link {
    int pattern, previous;
};

struct Join {
    const Table& table;
    Normal slots{}, widths{};
    RowSearch first, second;
    int stride = 0;
    std::vector<int> heads;
    std::vector<Link> links;
    std::array<Integer,budget+1> seen{};
    Integer stamp = 0, slices = 0, projected = 0;
    std::set<Vector> hits;

    explicit Join(const Table& data) : table(data) {}

    void meet(int start, int index, Normal v, int maximum) {
        // Multiple projected normals may fit a tuple. Keep each one's
        // compatible second normals, then intersect the restored values.
        ++stamp;
        for (int i = start; i >= 0; i = links[i].previous) {
            first.restore(table.patterns[links[i].pattern],v,maximum,
                          [&](int value) { seen[value] = stamp; });
        }
        second.restore(table.patterns[index],v,maximum,[&](int value) {
            if (seen[value] != stamp) return;
            v[0] = value;
            Vector output{};
            for (int i = 0; i < 5; ++i) output[slots[i]] = v[i]*widths[i];
            hits.insert(output);
        });
    }

    void slice(int a, int b, int room) {
        ++slices;
        for (int i = 1; i*widths[1] < room; ++i) projected += (room-i*widths[1])/widths[2];
        links.clear();
        std::fill(heads.begin(),heads.begin()+(room/widths[1]+1)*stride,-1);
        for (int i = 0; i < int(first.tests.size()); ++i) {
            first.tests[i].solve(a,b,room,widths[1],widths[2],[&](int x,int y) {
                int& head = heads[x*stride+y];
                links.push_back({i,head});
                head = int(links.size())-1;
            });
        }
        if (links.empty()) return;
        for (int j = 0; j < int(second.tests.size()); ++j) {
            second.tests[j].solve(a,b,room,widths[1],widths[2],[&](int x,int y) {
                int head = heads[x*stride+y];
                if (head < 0) return;
                int maximum = 1+(room-x*widths[1]-y*widths[2])/widths[0];
                meet(head,j,{0,x,y,a,b},maximum);
            });
        }
    }

    void run(int f, int g, int h, bool control) {
        int reference = int(h == 0);
        Pivot left(fields[f],h,reference), right(fields[g],h,reference);
        Vector steps{};
        slots = left.slots;
        for (int i = 0; i < 5; ++i)
            steps[slots[i]] = std::lcm(left.step[i],right.step[i]);
        if (std::accumulate(steps.begin(),steps.end(),0) > budget) return;
        std::stable_sort(slots.begin(),slots.end(),[&](int x,int y) { return steps[x] < steps[y]; });
        if (control) {
            std::swap(slots[0],slots[1]);
            std::swap(slots[3],slots[4]);
            std::swap(f,g);
        }
        for (int i = 0; i < 5; ++i) widths[i] = steps[slots[i]];
        first.init(table,f,h,slots,widths);
        second.init(table,g,h,slots,widths);
        stride = budget/widths[2]+1;
        heads.resize((budget/widths[1]+1)*stride);
        const int room = budget-widths[0];
        for (int a = 1; a*widths[3] < room; ++a) {
            int rest = room-a*widths[3];
            for (int b = 1; b*widths[4]+widths[1]+widths[2] <= rest; ++b)
                slice(a,b,rest-b*widths[4]);
        }
        if (control) for (int field : {fields[f],fields[g]}) {
            Pivot check(field,h,h);
            std::set<int> unused;
            for (const Vector& hit : hits) {
                assert(hit[h] == 0 && std::accumulate(hit.begin(),hit.end(),0) <= budget);
                assert(check.collect(table,hit,1,budget,unused));
            }
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    bool control = argc == 3 && std::string_view(argv[2]) == "--control";
    assert(argc == 2 || argc == 5 || control);
    Table table(argv[1]);
    Integer slices = 0, projected = 0, total = 0;
    for (int f = 0; f < 5; ++f) for (int g = f+1; g < 5; ++g) for (int h = 0; h < 6; ++h) {
        if (argc == 5 && (f != std::atoi(argv[2]) || g != std::atoi(argv[3])
                         || h != std::atoi(argv[4]))) continue;
        Join join(table);
        join.run(f,g,h,control);
        slices += join.slices;
        projected += join.projected;
        total += join.hits.size();
        std::cerr << fields[f] << ' ' << fields[g] << " pivot " << tails[h]
                  << " projections " << join.projected << " matches " << join.hits.size() << '\n';
        for (const Vector& row : join.hits) {
            for (int value : row) std::cout << value << ' ';
            std::cout << ((1 << f)|(1 << g)) << '\n';
        }
    }
    std::cerr << "Slices, projected, matches " << slices << ' ' << projected << ' ' << total << '\n';
    if (argc != 5) {
        assert(slices == 69683 && total == 8356);
        if (!control) assert(projected == 423736967);
    }
}
