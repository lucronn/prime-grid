// Move offsets between the two progressions before the grid intersection.
#include "rectwheel.hpp"
#include <cmath>

constexpr Word NewLimit = 1u << 27;

struct Path {
    Word start, stride, size, first_key, ratio;
    Word period = 1, mask = 1;

    Word entries() const {
        return size / period * __builtin_popcountll(mask)
             + __builtin_popcountll(mask & ((1u << (size % period)) - 1));
    }
};

Path build_path(Axis a, Word p) {
    Word start = first(a.origin, a.step, a.factor);
    assert(start < Side);
    return {start, a.factor, 1 + (Side - 1 - start) / a.factor,
            power(a.base, a.origin + a.step * start, p),
            power(a.base, a.step * a.factor, p)};
}

void restrict_path(Path& path, Axis a, Word g) {
    Word wheel = a.mask == 7 ? 1 : 3;
    // A matched quotient has to be a unit modulo g.
    Word extra = 1;
    if (path.size >= 1200) {
        if (g % 5 == 0) extra = 5;
        else if (g % 7 == 0) extra = 7;
    }
    path.period = wheel * extra;
    path.mask = 0;
    Word quotient = (a.origin + a.step * path.start) / a.factor;
    Word stride = a.step * (path.stride / a.factor);
    for (Word t = 0; t < path.period; ++t, quotient += stride) {
        if ((a.mask & (1u << (quotient % 3))) &&
            (extra == 1 || quotient % extra != 0))
            path.mask |= 1u << t;
    }
}

// With split k, every allowed long-axis offset moves to the short side.
// The long lookup then uses just one progression with stride k.
Word choose_split(const Path& small, const Path& large) {
    Word cost = large.entries(), width = small.entries(), best = 1;
    if (cost <= 2 * width) return best;
    Word per = __builtin_popcount(large.mask);
    for (Word k = large.period; k <= 48 && k <= large.size; k += large.period) {
        if (k == 1) continue;
        Word copies = (k / large.period) * per;
        Word setup = (copies - 1) * 24;
        if (copies * width > Side) break;
        Word proposed = (copies - 1) * width + (large.size + k - 1) / k + setup;
        if (proposed < cost) {
            best = k;
            cost = proposed;
        }
        if ((copies - 1) * width >= cost) break;
    }
    return best;
}

template<class Visit>
void walk(const Path& path, Word modulus, Word shift, Visit visit) {
    Word step = path.period;
    Word ratio = power(path.ratio, step, modulus);
    Ratio advance(power(ratio, 4, modulus), modulus);
    Word seed = Wide(path.first_key) * shift % modulus;
    for (Word bit = 0; bit < step && bit < path.size; ++bit) {
        if ((path.mask >> bit) & 1) {
            Word a = seed, b = Wide(a) * ratio % modulus;
            Word c = Wide(b) * ratio % modulus, d = Wide(c) * ratio % modulus;
            Word i = bit;
            for (; i + 3 * step < path.size; i += 4 * step) {
                visit(i, a);
                visit(i + step, b);
                visit(i + 2 * step, c);
                visit(i + 3 * step, d);
                a = advance(a);
                b = advance(b);
                c = advance(c);
                d = advance(d);
            }
            if (i < path.size) visit(i, a);
            if (i + step < path.size) visit(i + step, b);
            if (i + 2 * step < path.size) visit(i + 2 * step, c);
        }
        seed = Wide(seed) * path.ratio % modulus;
    }
}

struct Entry {
    Word key;
    uint16_t index, offset, next;
};

struct Balanced {
    std::array<Bucket, TableSize> buckets;
    std::array<Entry, Side> table;
    Wide before = 0, filtered = 0, entries = 0, removed = 0;
    Wide split_before = 0, split_after = 0, split_removed = 0;
    Wide floor = 0, split_floor = 0;
    Word splits = 0, parity = 0, best = 0, prime = 0, used = 0;

    void apply(const Rule& r, const std::vector<Cover>& rules, Mask& rows) {
        if (first(A/2, 2, r.mx) >= Side || first(B, 4, r.my) >= Side) return;
        Word branches = uncovered(r, rules);
        if (!branches) return;
        Word p = r.p;
        Axis col = axis(r, branches, true), row = axis(r, branches, false);
        Path x = build_path(col, p), y = build_path(row, p);
        restrict_path(x, col, 1);
        restrict_path(y, row, 1);
        before += x.entries() + y.entries();
        if (r.common % 4 == 0) {
            // Raising a column step to g/4 negates it. The row step gives one.
            bool odd = power(x.first_key, r.common/4, p) != power(y.first_key, r.common/4, p);
            x.size = (x.size + 1 - odd) / 2;
            if (odd) {
                x.start += x.stride;
                x.first_key = Wide(x.first_key) * x.ratio % p;
            }
            x.stride *= 2;
            x.ratio = Wide(x.ratio) * x.ratio % p;
            ++parity;
        }
        if (!x.size) return;
        restrict_path(x, col, r.common);
        restrict_path(y, row, r.common);
        bool transpose = x.entries() > y.entries();
        if (transpose) std::swap(x,y);
        Word width = x.entries(), height = y.entries();
        if (!width) return;
        filtered += width + height;
        Word split = choose_split(x, y);
        // Each pair of list entries covers only one address in this model.
        Word area = 4 * width * height;
        Word lower = Word(std::sqrt(double(area)));
        if (lower * lower < area) ++lower;
        assert(lower * lower >= area && (lower - 1) * (lower - 1) < area);
        floor += lower;
        Word count = 0;
        buckets.fill({0,0});
        auto insert = [&](Word offset, Word scale) {
            walk(x,p,scale,[&](Word index, Word key) {
                Bucket& b = buckets[key % TableSize];
                table[count] = {key, uint16_t(index), uint16_t(offset), b.link};
                b.link = ++count;
                b.tags |= Screen::tag(key);
            });
        };
        Path lookup = y;
        if (split == 1) insert(0,1);
        else {
            Word scale = 1, inverse = power(y.ratio, p-2, p);
            for (Word t = 0; t < split; ++t) {
                if ((y.mask >> (t % y.period)) & 1) insert(t,scale);
                scale = Wide(scale) * inverse % p;
            }
            lookup.size = (y.size + split - 1) / split;
            lookup.ratio = power(y.ratio, split, p);
            lookup.mask = lookup.period = 1;
            ++splits;
            split_before += width + height;
            split_after += count + lookup.size;
            split_floor += lower;
        }
        assert(count <= Side && count + lookup.entries() >= lower);
        entries += count + lookup.entries();
        Word hits = 0;
        walk(lookup,p,1,[&](Word block, Word key) {
            const auto& b = buckets[key % TableSize];
            if (!(b.tags & Screen::tag(key))) return;
            for (Word link = b.link; link; link = table[link-1].next) {
                const Entry& e = table[link-1];
                if (e.key != key) continue;
                Word j = block * split + e.offset;
                if (j >= y.size) continue;
                Word i = x.start + e.index * x.stride;
                j = y.start + j * y.stride;
                if (transpose) std::swap(i,j);
                if (!live(rows,i,j)) continue;
                Wide two = power(2,A + 4*i,p), three = power(3,B + 4*j,p);
                assert((two * three + 1) % p == 0);
                rows[(j * Side + i) >> 3] &= ~(1u << (i & 7));
                ++hits;
            }
        });
        removed += hits;
        if (split>1) split_removed += hits;
        if (hits>0) ++used;
        if (hits>best) {
            best = hits;
            prime = p;
        }
    }
};

int main(int argc, char** argv) {
    struct rlimit budget{22,23};
    assert(setrlimit(RLIMIT_CPU,&budget)==0 && argc == 2);
    std::string mode = argv[1];
    assert(mode=="balance" || mode=="reference");
    Mask rows(Side*Side/8);
    std::ifstream file("input.bits", std::ios::binary);
    file.read(reinterpret_cast<char*>(rows.data()), rows.size());
    assert(file.good());
    Catalog catalog(NewLimit);
    auto rules = covers(catalog);
    std::cout << "catalog " << catalog.checked << ' ' << rules.size() << ' ' << seconds() << std::endl;
    assert(rules.size()==24);
    double start = seconds();
    if (mode=="reference") {
        Screen ref;
        for (const Rule& r : catalog.fresh)
            if (r.p > Upper) ref.apply(r, rows, rules);
        ref.report("Reference",start);
        save("reference.bits",rows);
    } else {
        Balanced run;
        for (const Rule& r : catalog.fresh)
            if (r.p > Upper) run.apply(r, rules, rows);
        save("balance.bits",rows);
        std::cout << "parity, splits, profitable divisors " << run.parity << ' ' << run.splits << ' ' << run.used
                  << "\naxis before, filtered, final " << run.before << ' ' << run.filtered << ' ' << run.entries
                  << "\nminimum entries, subset of splits " << run.floor << ' ' << run.split_floor
                  << "\nsplit only before, after, removals " << run.split_before << ' ' << run.split_after << ' ' << run.split_removed
                  << "\nremoved, best, prime, seconds " << run.removed << ' ' << run.best << ' ' << run.prime << ' ' << seconds()-start << std::endl;
    }
}
