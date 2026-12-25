// Two homogeneous rows having coordinate axes, or one plus three
// axis-free rows. Each four-slot point has two free coordinates, the
// pivot and a coordinate axis of the three-space. Read output_cones.py.
#include "gfn_family_four_sign_pell24_output_demands.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Keep the coverage checks enabled
#endif

namespace {
using Key = std::uint64_t;
using Four = std::array<I,4>;
// Reuse the projected join when at most one slot is unspecified.
// A mask records destinations that already have a four-product formula.
struct Crossing {
    Search search{nullptr};
    const std::vector<Pattern> compact = adaptive(search.table);
    Results found;
    std::set<Vector> winners;
    I intervals = 0, first = 0, finalists = 0;

    bool matches(const Vector& v, int f) const {
        for (int h = 0; h < 6; ++h)
            if (four(search.destinations[0][6*f+h], compact, v)) return true;
        return false;
    }

    void full(const Vector& v, int mask) {
        ++finalists;
        int count = __builtin_popcount(unsigned(mask));
        for (int f = 4; f >= 0 && count < 4; --f)
            if (!(mask >> f & 1) && matches(v,f)) ++count;
        if (count >= 4) winners.insert(v);
    }

    void variable(Vector v, int mask, int missing, int room, int stride = 1, int allowed = 31) {
        assert(!v[missing] && room >= stride);
        ++intervals;
        int remaining = allowed & ~mask;
        int needed = 4-__builtin_popcount(unsigned(mask));
        assert(needed > 0);
        while (remaining) {
            const int f = 31-__builtin_clz(unsigned(remaining));
            remaining ^= 1<<f;
            for (int h = 0; h < 6 && !(found.all >> f & 1); ++h)
                search.test(v,room,search.destinations[missing][6*f+h],found);
            if (!found.touched.empty() || found.all) break;
            if (__builtin_popcount(unsigned(remaining)) < needed) return;
        }
        ++first;
        // Once any value works in the first successful field, recover
        // all possible last coordinates for the remaining destinations.
        for (const auto& field : search.destinations[missing])
            if ((remaining & ~found.all) >> field.index & 1)
                search.test(v,room,field,found);
        auto record = [&](int x) {
            if (x%stride == 0 && __builtin_popcount(unsigned(found.all | found.at[x])) >= needed) {
                v[missing] = x;
                winners.insert(v);
            }
        };
        if (__builtin_popcount(unsigned(found.all)) >= needed) {
            for (int x = stride; x <= room; x += stride) record(x);
        } else {
            for (int x : found.touched) record(x);
        }
        found.clear();
    }

    void report() const {
        std::cerr << "Intervals, first hits, full replays, distinct four-field settings "
                  << intervals << ' ' << first << ' ' << finalists << ' ' << winners.size() << '\n';
        for (const auto& v : winners) {
            for (int i = 0; i < 6; ++i) std::cout << (i ? " " : "") << v[i];
            std::cout << '\n';
        }
    }
};

// Each bit stands for a field and pivot. A non-axis homogeneous
// solution passes the necessary divisibility tests for every slot.
struct Divisibility {
    std::array<std::array<U,limit+1>,6> allowed{};
    std::array<U,32> outside{};

    Divisibility() {
        for (int f = 0; f < 5; ++f) {
            for (int mask = 0; mask < 32; ++mask)
                if (!(mask >> f & 1)) outside[mask] |= U(63) << (6*f);
            for (int h = 0; h < 6; ++h) {
                Vector denominators{};
                for (int i = 0; i < 6; ++i) {
                    int gap = t[i]-fields[f];
                    denominators[i] = gap/std::gcd(gap,t[i]-t[h]);
                }
                for (int i = 0; i < 6; ++i) {
                    I other = 1;
                    for (int j = 0; j < 6; ++j)
                        if (j != i) other = std::lcm(other,I(denominators[j]));
                    int d = denominators[i]/int(std::gcd(other,I(denominators[i])));
                    int step = d/std::gcd(d,12);
                    for (int x = 0; x <= limit; x += step)
                        allowed[i][x] |= U(1) << (6*f+h);
                }
            }
        }
    }

    U pivots(const Vector& v, int mask) const {
        U bits = outside[mask];
        for (int i = 0; i < 6; ++i) bits &= allowed[i][v[i]];
        return bits;
    }
};

struct Point {
    std::array<std::uint16_t,6> x{};
    int mask = 0;
};

struct Bucket {
    int free;
    std::array<int,4> slots{};
    std::vector<Key> points;

    explicit Bucket(int omitted) : free(omitted) {
        int index = 0;
        for (int i = 0; i < 6; ++i)
            if (!(free >> i & 1)) slots[index++] = i;
        assert(index == 4);
    }

    void add(int f, const Four& u, const Four& v, I g, I c) {
        // Positive points are exactly (x*u + y*v)/g with y = c*x mod g.
        const I left = std::accumulate(u.begin(), u.end(), I(0));
        const I right = std::accumulate(v.begin(), v.end(), I(0));
        const I cap = (limit-2)*g;
        assert(0 < right && right <= left && left < 40000000 && g > 0 && g < 10000000);
        for (I x = 1; left*x < cap; ++x) {
            const I first = (c*x+g-1)%g+1;
            for (I y = first; left*x+right*y <= cap; y += g) {
                Key key = 0;
                for (int j = 0; j < 4; ++j) {
                    I value = (x*u[j]+y*v[j])/g;
                    assert(0 < value && value < limit);
                    key = (key << 12) | value;
                }
                points.push_back((key << 5) | (1 << f));
            }
        }
    }

    void merge() {
        std::sort(points.begin(), points.end());
        std::size_t n = 0;
        for (Key key : points) {
            if (n && (points[n-1] >> 5) == (key >> 5)) points[n-1] |= key;
            else points[n++] = key;
        }
        points.resize(n);
        points.shrink_to_fit();
    }

    Point unpack(Key key) const {
        Point result;
        result.mask = int(key & 31);
        key >>= 5;
        for (int i = 3; i >= 0; --i) {
            result.x[slots[i]] = key & 4095;
            key >>= 12;
        }
        return result;
    }
};

struct Requirement {
    int mask;
    Vector step;
};

int mass(const Point& point) {
    return std::accumulate(point.x.begin(), point.x.end(), 0);
}

struct Pressures {
    using Bits = __uint128_t;
    std::vector<Requirement> requirements;
    std::array<std::vector<Bits>,6> pass;
    I projections = 0, completions = 0, partials = 0;

    Crossing& cross;
    const int field;
    Pressures(const std::vector<Requirement>& all, int f, Crossing& owner)
        : cross(owner), field(f) {
        for (const auto& req : all)
            if (!(req.mask >> f & 1)) requirements.push_back(req);
        assert(requirements.size() <= 128);
        for (int i = 0; i < 6; ++i) {
            pass[i].resize(limit+1);
            for (std::size_t j = 0; j < requirements.size(); ++j)
                for (int x = 0; x <= limit; x += requirements[j].step[i])
                    pass[i][x] |= Bits(1) << j;
        }
    }

    void visit(const Point& point, int a, int b) {
        Bits possible = ~Bits(0);
        for (int i = 0; i < 6; ++i) possible &= pass[i][point.x[i]];
        if (!possible) return;
        const int left = limit-mass(point);
        while (possible) {
            Key low = Key(possible);
            const int at = low ? __builtin_ctzll(low) : 64+__builtin_ctzll(Key(possible>>64));
            possible &= possible-1;
            const auto& req = requirements[at];
            if (req.step[a]+req.step[b] > left) continue;
            ++projections;
            Vector v{};
            std::copy(point.x.begin(), point.x.end(), v.begin());
            if (req.step[a] < req.step[b]) std::swap(a,b);
            for (int x = req.step[a]; x+req.step[b] <= left; x += req.step[a]) {
                ++partials;
                completions += (left-x)/req.step[b];
                v[a] = x;
                cross.variable(v,1<<field,b,left-x,req.step[b],req.mask);
            }
        }
    }
};

struct Joins {
    std::array<I,3> pairs{}, completions{};

    Crossing& cross;
    Divisibility divisibility;
    I partitions = 0, probes = 0, marked = 0;
    explicit Joins(Crossing& owner) : cross(owner) {}

    // If three rows have axes, two of their omitted pairs intersect,
    // or all three pairs partition the six coordinates. Intersecting
    // pairs are handled by the interval search. In the partition case
    // a single complementary bucket covers the third row. Its bit
    // filter only rejects absent keys, with binary search on hits.
    const Bucket* third = nullptr;
    std::vector<Key> bits;
    static Key index(Key key) { return (key*11400714819323198485ull) >> 40; }

    void prepare(const Bucket& b) {
        third = &b;
        bits.assign(1<<18, 0);
        for (Key key : b.points) {
            Key j = index(key>>5);
            bits[j>>6] |= Key(1) << (j&63);
        }
    }

    int complement(const Vector& v) const {
        Key key = 0;
        for (int i : third->slots) key = (key << 12) | v[i];
        const Key j = index(key);
        if (!(bits[j>>6] >> (j&63) & 1)) return 0;
        auto it = std::lower_bound(third->points.begin(),third->points.end(),key<<5);
        return it != third->points.end() && (*it>>5) == key ? int(*it&31) : 0;
    }

    void complete(const Vector& v, int mask) {
        // Cases with two exceptional rows are covered by the separate
        // exception join. At least one additional row here is homogeneous.
        if (__builtin_popcount(unsigned(mask)) > 2) {
            cross.full(v,mask);
            return;
        }
        const int other = complement(v) & ~mask;
        if (other) {
            ++partitions;
            cross.full(v,mask | other);
            return;
        }
        for (U bits = divisibility.pivots(v,mask); bits; bits &= bits-1) {
            ++probes;
            int i = __builtin_ctz(bits);
            if (four(cross.search.destinations[0][i],cross.compact,v)) {
                ++marked;
                cross.full(v,mask | (1<<(i/6)));
                return;
            }
        }
    }

    void visit(const Point& a, const Point& b, int holes) {
        const int mask = a.mask | b.mask;
        if (!(mask & (mask-1))) return;
        int sum = 0;
        for (int i = 0; i < 6; ++i) {
            if (a.x[i] && b.x[i] && a.x[i] != b.x[i]) return;
            sum += a.x[i] | b.x[i];
        }
        int room = limit-sum;
        if (room < holes) return;
        ++pairs[holes];
        Vector v{};
        for (int i = 0; i < 6; ++i) v[i] = a.x[i] | b.x[i];
        if (!holes) {
            complete(v,mask);
            ++completions[0];
            return;
        }
        int i = int(std::find(v.begin(),v.end(),0)-v.begin());
        if (holes == 1) cross.variable(v,mask,i,room);
        else {
            int j = int(std::find(v.begin()+i+1,v.end(),0)-v.begin());
            for (int x = 1; x < room; ++x) {
                v[i] = x;
                cross.variable(v,mask,j,room-x);
            }
        }
        if (holes == 1) completions[1] += room;
        if (holes == 2) completions[2] += I(room)*(room-1)/2;
    }

    void join(const Bucket& a, const Bucket& b) {
        const int holes = __builtin_popcount(unsigned(a.free & b.free));
        if (holes == 2) {
            // Identical four coordinates. After merging within a bucket
            // the field mask stores every known owner.
            for (Key key : a.points) {
                Point v = a.unpack(key);
                visit(v, v, 2);
            }
            return;
        }
        int left = 63 ^ (a.free | b.free);
        const int i = __builtin_ctz(unsigned(left));
        left &= left-1;
        const int j = __builtin_ctz(unsigned(left));
        left &= left-1;
        const int k = left ? __builtin_ctz(unsigned(left)) : i;
        unsigned shift = 63;
        while ((Key(1) << (64-shift)) < 2*b.points.size()) --shift;
        auto bucket = [&](const Point& v) {
            Key code = (Key(v.x[i]) << 24) | (Key(v.x[j]) << 12) | v.x[k];
            return (code*11400714819323198485ull) >> shift;
        };
        std::vector<int> head(Key(1) << (64-shift),-1);
        std::vector<int> next;
        std::vector<Point> points;
        next.reserve(b.points.size());
        points.reserve(b.points.size());
        for (Key key : b.points) {
            const Point v = b.unpack(key);
            auto& start = head[bucket(v)];
            next.push_back(start);
            start = int(points.size());
            points.push_back(v);
        }
        for (Key key : a.points) {
            const Point v = a.unpack(key);
            for (int index = head[bucket(v)]; index >= 0; index = next[index])
                visit(v, points[index], holes);
        }
    }
};

template<class Receiver>
void read_planes(Receiver accept) {
    int f, h, axis;
    I g, c;
    Four u{}, v{};
    while (std::cin >> f && f != -1) {
        std::cin >> h >> axis >> g >> c;
        for (I& x : u) std::cin >> x;
        for (I& x : v) std::cin >> x;
        assert(std::cin && 0 <= f && f < 5 && h != axis);
        accept(f,h,axis,u,v,g,c);
    }
    assert(std::cin && f == -1);
}

// The source has both an axis and a free pivot. Keep the pivot free
// while testing every value of the axis in a second field. Other cases
// with an exceptional second field are also covered by same_x.
void same_pivot() {
    Search search(nullptr);
    const auto compact = adaptive(search.table);
    std::array<std::vector<Marked>,6> tests;
    for (int h = 0; h < 6; ++h) {
        tests[h].reserve(5);
        for (int f = 0; f < 5; ++f) tests[h].emplace_back(f,h,compact);
    }

    Results found;
    std::map<Vector,int> hits;
    I points = 0, checks = 0, whole = 0, matches = 0;
    read_planes([&](int f, int h, int axis, const Four& u, const Four& v, I g, I c) {
        Bucket bucket((1<<h) | (1<<axis));
        bucket.add(f,u,v,g,c);
        points += bucket.points.size();
        for (Key key : bucket.points) {
            Point point = bucket.unpack(key);
            Vector row{};
            std::copy(point.x.begin(),point.x.end(),row.begin());
            const int room = limit-1-mass(point);
            for (const auto& test : tests[h]) {
                const int other = test.field.index;
                if (f == other || !test.possible(row)) continue;
                ++checks;
                search.test(row,room,search.destinations[axis][6*other+h],found);
                auto save = [&](int x) {
                    ++matches;
                    row[axis] = x;
                    hits[row] |= (1<<f) | (1<<other);
                };
                if (found.all) {
                    ++whole;
                    for (int x = 1; x <= room; ++x) save(x);
                } else {
                    for (int x : found.touched) save(x);
                }
                row[axis] = 0;
                found.clear();
            }
        }
    });

    for (const auto& [row,mask] : hits) {
        int pivot = int(std::find(row.begin(),row.end(),0)-row.begin());
        assert(pivot < 6 && std::count(row.begin(),row.end(),0) == 1);
        for (const auto& test : tests[pivot]) {
            if (!(mask >> test.field.index & 1)) continue;
            search.verify(row,1,test.direct,found);
            assert(found.all == 1<<test.field.index);
            found.clear();
        }
        for (int value : row) std::cout << value << ' ';
        std::cout << mask << '\n';
    }
    std::cerr << "Axis projections, passes, whole intervals, matches, distinct "
              << points << ' ' << checks << ' ' << whole << ' ' << matches << ' ' << hits.size() << '\n';
    assert(points == 10609321);
}

// Merge the three pair streams. Any row in a distinct third field may
// use any pivot, including the same one. Keep all matching completions
// for a separate rank calculation across all five fields.
void third_destination(const char* table) {
    Search search(table);
    std::map<Vector,int> seeds;
    Vector v{};
    int mask;
    I raw = 0, assignments = 0, whole = 0;
    while (std::cin >> v[0]) {
        for (int i = 1; i < 6; ++i) std::cin >> v[i];
        std::cin >> mask;
        assert(std::cin && mask > 0 && mask < 32 && __builtin_popcount(unsigned(mask)) >= 2);
        assert(std::count(v.begin(),v.end(),0) == 1 && *std::min_element(v.begin(),v.end()) == 0);
        seeds[v] |= mask;
        ++raw;
    }
    assert(std::cin.eof());
    Results found;
    std::set<Vector> triples;
    for (const auto& [row,labels] : seeds) {
        int missing = int(std::find(row.begin(),row.end(),0)-row.begin());
        int room = limit-std::accumulate(row.begin(),row.end(),0);
        assert(room >= 1);
        assignments += room;
        for (int f = 0; f < 5; ++f) {
            if (!(labels >> f & 1)) continue;
            const auto& field = search.destinations[missing][6*f+missing];
            search.verify(row,room,field,found);
            assert(found.all == 1<<f);
            found.clear();
        }
        if (__builtin_popcount(unsigned(labels)) >= 3) found.all = labels;
        for (const auto& field : search.destinations[missing]) {
            if (found.all) break;
            if (labels >> field.index & 1) continue;
            if (table) search.verify(row,room,field,found);
            else search.test(row,room,field,found);
        }
        Vector completed = row;
        auto record = [&](int x) {
            completed[missing] = x;
            triples.insert(completed);
        };
        if (found.all) {
            ++whole;
            for (int x = 1; x <= room; ++x) record(x);
        } else {
            for (int x : found.touched) record(x);
        }
        found.clear();
    }
    std::cerr << "Raw pairs, distinct, assignments, whole intervals, distinct triples "
              << raw << ' ' << seeds.size() << ' ' << assignments << ' ' << whole
              << ' ' << triples.size() << '\n';
    for (const auto& row : triples) {
        for (int i = 0; i < 6; ++i) std::cout << (i ? " " : "") << row[i];
        std::cout << '\n';
    }
}

void census() {
    std::vector<Bucket> buckets;
    for (int i = 1; i < 64; ++i)
        if (__builtin_popcount(unsigned(i)) == 2) buckets.emplace_back(i);
    read_planes([&](int f, int h, int axis, const Four& u, const Four& v, I g, I c) {
        const int free = (1<<h) | (1<<axis);
        for (auto& bucket : buckets)
            if (bucket.free == free) bucket.add(f,u,v,g,c);
    });
    std::vector<Requirement> triple;
    Requirement req{};
    while (std::cin >> req.mask) {
        for (int& x : req.step) std::cin >> x;
        assert(std::cin);
        triple.push_back(req);
    }
    assert(triple.size() == 211);
    Crossing cross;
    std::vector<Pressures> masks;
    for (int field = 0; field < 5; ++field) masks.emplace_back(triple,field,cross);
    I raw = 0, merged = 0;
    for (auto& bucket : buckets) {
        raw += bucket.points.size();
        bucket.merge();
        merged += bucket.points.size();
        const int a = __builtin_ctz(unsigned(bucket.free));
        const int b = __builtin_ctz(unsigned(bucket.free & (bucket.free-1)));
        for (Key key : bucket.points) {
            Point v = bucket.unpack(key);
            for (int field = 0; field < 5; ++field)
                if (v.mask >> field & 1) masks[field].visit(v,a,b);
        }
    }
    std::cerr << "Raw, merged " << raw << ' ' << merged << '\n';
    for (const auto& m : masks)
        std::cerr << "One axis: marks, partials, completions " << m.projections << ' '
                  << m.partials << ' ' << m.completions << '\n';

    std::sort(buckets.begin(),buckets.end(),[](const Bucket& a, const Bucket& b) {
        return a.points.size() > b.points.size();
    });
    cross.report();
    cross.winners.clear();
    Joins joins(cross);
    for (int i = 0; i < 15; ++i) for (int j = i; j < 15; ++j) {
        if (!(buckets[i].free & buckets[j].free)) {
            int needed = 63 ^ buckets[i].free ^ buckets[j].free;
            for (const auto& bucket : buckets)
                if (bucket.free == needed) joins.prepare(bucket);
            assert(joins.third && joins.third->free == needed);
        }
        joins.join(buckets[i],buckets[j]);
    }
    std::cerr << "Partition hits, marked probes, marked hits " << joins.partitions << ' '
              << joins.probes << ' ' << joins.marked << '\n';
    cross.report();
    for (int i = 0; i < 3; ++i)
        std::cerr << "Two axes: free slots, pairs, completions " << i << ' '
                  << joins.pairs[i] << ' ' << joins.completions[i] << '\n';
}
} // namespace

int main(int argc, char** argv) {
    if ((argc == 2 || argc == 3) && std::string_view(argv[1]) == "--third") {
        third_destination(argc == 3 ? argv[2] : nullptr);
        return std::cout ? 0 : 1;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--same") {
        same_pivot();
        return std::cout ? 0 : 1;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--finish") {
        Crossing cross;
        Vector v{};
        int mask;
        I seeds = 0;
        while (std::cin >> v[0]) {
            for (int i = 1; i < 6; ++i) std::cin >> v[i];
            std::cin >> mask;
            assert(std::cin && mask > 0 && mask < 32);
            int room = limit-std::accumulate(v.begin(),v.end(),0);
            assert(room >= 0 && *std::min_element(v.begin(),v.end()) >= 0);
            int missing = int(std::find(v.begin(),v.end(),0)-v.begin());
            if (missing < 6) {
                assert(std::count(v.begin(),v.end(),0) == 1);
                cross.variable(v,mask,missing,room);
            } else cross.full(v,mask);
            ++seeds;
        }
        assert(std::cin.eof());
        std::cerr << "External seeds " << seeds << '\n';
        cross.report();
        return 0;
    }
    if (argc != 1) return 2;
    census();
}
