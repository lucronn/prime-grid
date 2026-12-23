// Compare the four fixed short slopes against the ordinary grid sweeps.
#include "rectbalance.hpp"

constexpr Word Limit = 1u << 28;

struct Diagonal {
    int slope = 0;
    Word step = 1;
    bool transpose = false;
};

// In a progression with both indices starting at zero, the projected
// ratio in one direction can agree with a short step in the other.
Diagonal choose_direction(const Path& x, const Path& y, const Rule& r) {
    Diagonal best;
    int saving = 256;
    if (x.size < 360 || y.size < 360) return best;
    const int nx = x.entries(), ny = y.entries();
    const Word p = r.p;
    for (Word q : {5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u, 47u}) {
        if (r.common % q) continue;
        Word left = power(x.ratio, r.common/q, p);
        Word right = power(y.ratio, r.common/q, p);
        Word sx = 1, sy = 1;
        for (int k=1; k<=4; ++k) {
            sx = Wide(sx)*left % p;
            sy = Wide(sy)*right % p;
            const int dx = nx - int((x.size + k*(y.size-1) + q-1)/q);
            const int dy = ny - int((y.size + k*(x.size-1) + q-1)/q);
            if (dx <= saving && dy <= saving) break;
            if (dx > saving && (sx == right || Wide(sx)*right % p == 1)) {
                best = {sx == right ? k : -k, q, false};
                saving = dx;
            }
            if (dy > saving && (sy == left || Wide(sy)*left % p == 1)) {
                best = {sy == left ? k : -k, q, true};
                saving = dy;
            }
        }
    }
    return best;
}

Word signed_power(Word base, int exponent, Word p) {
    return power(base, exponent < 0 ? int(p-1) + exponent : exponent, p);
}

// Replace index i by a progression z=i-cj and the row ratio by Y/X^c.
// Both axes still start at their first multiples of the forced stride.
int compress(Path& x, Path& y, Axis a, Axis b, Diagonal line, Word p) {
    int c = line.slope, q = line.step;
    int64_t u = (a.origin + a.step*x.start) / a.factor;
    int64_t v = (b.origin + b.step*y.start) / b.factor;
    int shift = c*int(y.size-1);
    int lo = std::min(-shift, 0);
    int hi = int(x.size-1) + std::max(-shift, 0);
    int origin = lo;
    while ((b.step*(u + int64_t(a.step)*origin) - int64_t(c)*a.step*v) % q)
        ++origin;
    assert(origin < lo + q && origin <= hi);
    x.first_key = Wide(x.first_key)*signed_power(x.ratio, origin, p) % p;
    y.ratio = Wide(y.ratio)*signed_power(x.ratio, -c, p) % p;
    x.ratio = power(x.ratio, q, p);
    x.size = 1 + (hi-origin)/q;
    x.period = x.mask = 1;
    return origin;
}

struct Tilted {
    std::array<Bucket, TableSize> buckets;
    std::array<uint16_t, Side> next;
    std::array<Word, Side> keys;
    Wide original = 0, entries = 0, affected = 0;
    Word tilted = 0, removed = 0, by_line = 0, active = 0;
    Word best = 0, winner = 0, best_tilt = 0, tilt_prime = 0;
    std::ofstream proof{"proof.txt"};

    void apply(const Rule& r, Mask& rows, const std::vector<Cover>& rules) {
        if (first(A/2, 2, r.mx) >= Side || first(B, 4, r.my) >= Side) return;
        Word allowed = uncovered(r, rules);
        if (!allowed) return;
        Word p = r.p;
        Axis a = axis(r, allowed, true), b = axis(r, allowed, false);
        Path x = build_path(a,p), y = build_path(b,p);
        restrict_path(x,a,1);
        restrict_path(y,b,1);
        Word before = x.entries() + y.entries();
        original += before;
        auto line = choose_direction(x,y,r);
        if (!line.slope) line.transpose = x.entries() > y.entries();
        if (line.transpose) {
            std::swap(x,y);
            std::swap(a,b);
        }
        int origin = 0, width = x.size;
        if (line.slope) {
            origin = compress(x,y,a,b,line,p);
            affected += before;
            ++tilted;
        }
        entries += x.entries() + y.entries();
        assert(x.size <= Side && x.entries()+y.entries() <= before);
        // Keep the table local for short lists. The full residue is checked on a tag hit.
        const Word slots = x.entries() <= 1024 ? 2048 : x.entries() <= 4096 ? 8192 : TableSize;
        std::fill_n(buckets.begin(), slots, Bucket{0,0});
        walk(x,p,1,[&](Word i, Word key) {
            auto& slot = buckets[key & (slots-1)];
            keys[i] = key;
            next[i] = slot.link;
            slot.link = i+1;
            slot.tags |= Screen::tag(key);
        });
        Word hits = 0;
        walk(y,p,1,[&](Word j, Word key) {
            const auto& slot = buckets[key & (slots-1)];
            if (!(slot.tags & Screen::tag(key))) return;
            for (Word link = slot.link; link; link=next[link-1]) {
                if (keys[link-1] != key) continue;
                int u = origin + int(line.step*(link-1)) + line.slope*int(j);
                if (u < 0 || u >= width) continue;
                Word col = x.start + x.stride*u, row = y.start + y.stride*j;
                if (line.transpose) std::swap(col,row);
                if (!live(rows,col,row)) continue;
                Wide two = power(2,A+4*col,p), three = power(3,B+4*row,p);
                assert((two*three+1) % p == 0);
                rows[(row*Side+col)>>3] &= ~(1u << (col&7));
                proof << col << ' ' << row << ' ' << p << '\n';
                ++hits;
            }
        });
        removed += hits;
        if (hits) ++active;
        if (hits > best) {
            best = hits;
            winner = p;
        }
        if (line.slope) {
            by_line += hits;
            if (hits > best_tilt) {
                best_tilt = hits;
                tilt_prime = p;
            }
        }
    }

    void report(double start) {
        proof.close();
        assert(proof.good());
        std::cout << "Entries before, after, originally tilted subset " << original << ' '
                  << entries << ' ' << affected << "\nTilted, hits, best, prime "
                  << tilted << ' ' << by_line << ' ' << best_tilt << ' ' << tilt_prime
                  << "\nRemoved, active, best, prime, CPU s " << removed << ' ' << active
                  << ' ' << best << ' ' << winner << ' ' << seconds()-start << std::endl;
    }
};

int main(int argc, char** argv) {
    struct rlimit budget{42,43};
    assert(setrlimit(RLIMIT_CPU,&budget)==0 && argc==2);
    Word bound = std::stoul(argv[1]);
    assert(NewLimit < bound && bound <= Limit);
    Mask rows(Side*Side/8);
    std::ifstream input("input.bits",std::ios::binary);
    input.read(reinterpret_cast<char*>(rows.data()),rows.size());
    assert(input.good());
    Catalog catalog(bound);
    auto rules = covers(catalog);
    assert(rules.size()==24);
    std::cout << "Catalog CPU s " << seconds() << std::endl;

    Tilted run;
    double start = seconds();
    for (const Rule& r : catalog.fresh)
        if (r.p > NewLimit) run.apply(r,rows,rules);
    run.report(start);

    Mask other(Side*Side/8);
    input.seekg(0);
    input.read(reinterpret_cast<char*>(other.data()),other.size());
    assert(input.good());
    Screen baseline;
    start = seconds();
    for (const Rule& r : catalog.fresh)
        if (r.p > NewLimit) baseline.apply(r,other,rules);
    baseline.report("Reference",start);
    assert(baseline.entries == run.original);
    assert(other == rows);
    save("verified.bits",rows);
}
