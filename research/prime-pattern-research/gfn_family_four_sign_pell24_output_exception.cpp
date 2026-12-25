// Join exceptional four-product output rows. Input is output_rational.py
// --table. Default: two exceptional rows. For --marks or --both, supply
// output_spaces.py --table as the next argument. Each output row has the
// six multipliers (a missing pivot is zero), then a destination mask.
// A single bit denotes an exceptional row with two compatible homogeneous
// no-axis rows. Two bits denote a pair of exceptional rows.
#define PELL_RATIONAL_LIBRARY
#include "gfn_family_four_sign_pell24_output_rational.cpp"
#define PELL_PRESSURE_LIBRARY
#include "gfn_family_four_sign_pell24_output_pressure.cpp"

#include <deque>
#include <memory>

namespace {
using Word = std::uint32_t;
using Packed = std::uint64_t;

void emit(const Vector& v, int mask) {
    for (int x : v) std::cout << x << ' ';
    std::cout << mask << '\n';
}

// Index a pair of query pivots at a time. Each smaller-field row
// contributes a single hash of the three coordinates avoiding its own
// pivot and both query pivots. When there are four available coordinates,
// use the last three. Every hit is checked on ALL common coordinates.
// Compile with -DPELL_EXCEPTION_REPLAY to use one query pivot at a time,
// hash four common slots, stream unsorted classes, and test the full
// no-axis normal table with the known slots reversed.
#ifdef PELL_EXCEPTION_REPLAY
constexpr int width = 1;
#else
constexpr int width = 2;
#endif
using KeySlots = std::array<int,5-width>;

Packed pack(const Vector& row, int f, int h) {
    Packed code = f;
    for (int i = 0; i < 6; ++i) if (i != h) code = (code << 12) | row[i];
    return code;
}

struct Pairs {
    int group = -1;
    std::array<KeySlots,6-width> keys{};
    Vector key_for_pivot{};
    // The smaller fields arrive first. Store each row with its pivot
    // implicit in its block, then stream the largest field against them.
    std::array<std::deque<Packed>,6> blocks;
    std::array<Word,7> starts{};
    static constexpr Word banks = 1u << 21;
    static constexpr Word tag = 255;
    std::vector<Word> offset, entries;
    std::map<Vector,int> hits;

    Word hash(const Vector& row, int index) const {
        Packed key = index;
        for (int i : keys[index]) key = (key << 12) | row[i];
        return Word((key*11400714819323198485ull) >> 32);
    }

    static Word bank(Word key) {
        return (key >> 8) & (banks-1);
    }

    Vector unpack(Word id, int& f, int& h) const {
        h = 0;
        while (id >= starts[h+1]) ++h;
        Packed code = blocks[h][id-starts[h]];
        Vector row{};
        for (int i = 5; i >= 0; --i) if (i != h) {
            row[i] = int(code & 4095);
            code >>= 12;
        }
        f = int(code);
        return row;
    }

    void query(int f, int h, const Vector& row) {
        for (int index = 0; index < 6-width; ++index) {
            Word key = hash(row,index);
            Word k = bank(key);
            for (Word pos = offset[k]; pos < offset[k+1]; ++pos) {
                Word entry = entries[pos];
                if ((entry & tag) != (key & tag)) continue;
                int g, other;
                Vector prior = unpack(entry >> 8,g,other);
                if (g <= f) continue;
                Vector joined = row;
                joined[h] = prior[h];
                prior[other] = row[other];
                if (joined != prior) continue;
                if (std::accumulate(joined.begin(),joined.end(),0)+(h == other) > limit) continue;
                // Any one certified pair suffices for further row checks.
                hits.emplace(joined,(1 << f) | (1 << g));
            }
        }
    }

    void build() {
        ++group;
        assert(group < 6/width);
        int next = 0;
        key_for_pivot.fill(0);
        for (int j = 0; j < 6; ++j) if (j/width != group) {
            int pos = 0;
            key_for_pivot[j] = next;
            for (int i = 0; i < 6; ++i)
                if (i != j && i/width != group) keys[next][pos++] = i;
            assert(pos == 5-width);
            ++next;
        }
        for (int i = 0; i < 6; ++i)
            starts[i+1] = starts[i]+Word(blocks[i].size());
        Word size = starts[6];
        assert(size < (1u << 24));
        offset.assign(banks+1,0);
        for (Word id = 0; id < size; ++id) {
            int f,h;
            auto row = unpack(id,f,h);
            ++offset[bank(hash(row,key_for_pivot[h]))];
        }
        std::partial_sum(offset.begin(),offset.end(),offset.begin());
        entries.resize(offset.back());
        assert(entries.size() == size);
        for (Word id = 0; id < size; ++id) {
            int f,h;
            auto row = unpack(id,f,h);
            Word key = hash(row,key_for_pivot[h]);
            entries[--offset[bank(key)]] = (id << 8) | (key & tag);
        }
        for (Word id = 0; id < size; ++id) {
            int f,h;
            auto row = unpack(id,f,h);
            if (h/width == group && f < 4) query(f,h,row);
        }
        std::cerr << "Rows indexed, accumulated matches " << size << ' ' << hits.size() << '\n';
    }

    void visit(int f, int h, const Vector& row) {
        if (f) {
            assert(offset.empty());
            blocks[h].push_back(pack(row,f,h));
        } else {
            while (group < h/width) build();
            assert(group == h/width);
            query(f,h,row);
        }
    }

    void finish() {
        while (group+1 < 6/width) build();
        int partial = 0;
        for (auto& [row,mask] : hits) {
            partial += std::count(row.begin(),row.end(),0);
            emit(row,mask);
        }
        std::cerr << "Two exceptional rows, common pivot, distinct pivots "
                  << hits.size() << ' ' << partial << ' ' << hits.size()-partial << '\n';
    }
};

struct Marks {
    Table table;
    std::array<std::array<Word,limit+1>,6> flags{};
    std::array<std::vector<Pivot>,6> pivots;
    std::array<std::vector<Packed>,6> marked;
    std::set<std::pair<Vector,int>> hits;

    explicit Marks(const char* path) : table(path) {
        // A bit for each (destination, pivot). A zero multiplier is an
        // unknown and passes every divisibility condition at this stage.
        for (int m = 0; m < 6; ++m) {
            for (int f = 0; f < 5; ++f) for (int h = 0; h < 6; ++h) {
                auto& pivot = pivots[m].emplace_back(fields[f],h,m);
                if (m != 0) continue;
                Vector step{1,1,1,1,1,1};
                for (int j = 0; j < 5; ++j) step[pivot.slots[j]] = pivot.step[j];
                for (int i = 0; i < 6; ++i)
                    for (int x = 0; x <= limit; x += step[i])
                        flags[i][x] |= 1u << (6*f+h);
            }
        }
        // On the first control, one field leaves the missing slot
        // free and the other accepts 38. On the second, the fields
        // require respectively 765 and 38.
        Vector control{0,816,324,230,51,44};
        assert(common(control,0,1u | (1u << 8)));
        assert(!common(control,0,2u | (1u << 8)));
    }

    bool collect(const Pivot& pivot, const Vector& v, int room, std::set<int>& out) const {
#ifndef PELL_EXCEPTION_REPLAY
        return pivot.collect(table,v,1,room,out);
#else
        Target x{};
        for (int i = 1; i < 5; ++i) x[5-i] = pivot.weights[i]*v[pivot.slots[i]];
        for (const auto& group : table.patterns) {
            if (known_dot(group.first,x)) continue;
            for (const auto& n : group.seconds) {
                Integer num = -known_dot(n,x);
                Integer den = n[0]*pivot.weights[0];
                if (pivot.fixed) {
                    if (num == den*v[pivot.slots[0]]) return true;
                } else if (num%den == 0 && num/den > 0 && num/den <= room) {
                    out.insert(int(num/den));
                }
            }
        }
        return false;
#endif
    }

    // Find two different other fields permitting the SAME completion.
    // A row whose pivot equals m accepts the entire remaining interval.
    bool common(const Vector& v, int m, Word live) const {
        int room = limit-std::accumulate(v.begin(),v.end(),0);
        std::set<int> seen;
        bool free = false;
        while (live) {
            int f = __builtin_ctz(live)/6;
            Word choices = live & (63u << (6*f));
            live ^= choices;
            std::set<int> found;
            bool all = false;
            while (choices) {
                int bit = __builtin_ctz(choices);
                choices &= choices-1;
                if (collect(pivots[m][bit],v,room,found)) {
                    all = true;
                    break;
                }
            }
            if (all) {
                if (free || !seen.empty()) return true;
                free = true;
            } else if (!found.empty()) {
                if (free) return true;
                for (int x : found) if (!seen.insert(x).second) return true;
            }
        }
        return false;
    }

    void visit(int f, int h, const Vector& row) {
        Word live = ~(63u << (6*f));
        for (int i = 0; i < 6; ++i) live &= flags[i][row[i]];
        if (!live) return;
        int first = __builtin_ctz(live)/6;
        if (!(live & ~(63u << (6*first)))) return;
        marked[h].push_back(pack(row,f,h));
        if (common(row,h,live)) hits.emplace(row,f);
    }

    void finish() {
        std::array<Integer,5> counts{}, passed{};
        for (auto& values : marked) {
            std::sort(values.begin(),values.end());
            auto end = std::unique(values.begin(),values.end());
            for (auto it = values.begin(); it != end; ++it) ++counts[*it >> 60];
        }
        for (const auto& [row,f] : hits) {
            emit(row,1 << f);
            ++passed[f];
        }
        for (int f = 0; f < 5; ++f) {
            std::cerr << "Field, two marked, two compatible " << fields[f]
                      << ' ' << counts[f] << ' ' << passed[f] << '\n';
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    bool marks = argc == 3 && std::string_view(argv[1]) == "--marks";
    bool both = argc == 3 && std::string_view(argv[1]) == "--both";
    if (argc != 1 && !marks && !both) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Pairs pairs;
    std::unique_ptr<Marks> check;
    if (marks || both) check = std::make_unique<Marks>(argv[2]);
    auto visit = [&](int f, int h, const Vector& row, unsigned) {
        if (!marks) pairs.visit(f,h,row);
        if (check) check->visit(f,h,row);
    };
#ifdef PELL_EXCEPTION_REPLAY
    rational::stream_raw(std::cin,visit);
#else
    rational::stream(std::cin,visit);
#endif
    if (!marks) pairs.finish();
    if (check) check->finish();
    return std::cout ? 0 : 1;
}
