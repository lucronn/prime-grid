// The original catalog gives forced column/row multipliers for every trial prime.
#include "rectcore.hpp"

constexpr Word Lower = 1u << 24, Upper = 1u << 26;
constexpr Word Column = 1, Row = 2, Both = Column | Row;
constexpr Word TableSize = 1u << 14;

Word period(const Rule& r) {
    return r.mx * r.my * r.common;
}

// Which exponent can be the unique multiple of three?
Word branches(const Rule& r) {
    if (r.mx % 3 == 0) return Column;
    if (r.my % 3 == 0) return Row;
    return Both;
}

struct Cover {
    Word width, u, v, blocked, prime;
};

std::vector<Cover> covers(const Catalog& catalog) {
    std::vector<Cover> rules;
    for (auto r : catalog.prior) {
        Word m = period(r), h = std::gcd(m, 6u), w = m / h;
        if (r.p > Trial || w <= 1 || w > 127 || std::gcd(w, 6u) != 1) continue;
        // A primitive pair generates the entire kernel modulo w.
        Word left = power(4, h, r.p), right = power(r.p - 3, h, r.p);
        bool found = false;
        for (Word u = 0; u < w && !found; ++u) {
            Word x = power(left, u, r.p);
            for (Word v = 0; v < w; ++v) {
                if (Wide(x) * power(right, v, r.p) % r.p != 1) continue;
                if (std::gcd(std::gcd(u, v), w) != 1) continue;
                rules.push_back({w, u, v, branches(r), r.p});
                found = true;
                break;
            }
        }
        assert(found);
    }
    return rules;
}

Word uncovered(const Rule& r, const std::vector<Cover>& rules) {
    Word p = r.p, m = period(r), allowed = branches(r);
    for (const auto& c : rules) {
        if (!(allowed & c.blocked) || m % c.width != 0) continue;
        Word x = power(4, c.u, p), y = power(p - 3, c.v, p);
        if (power(Wide(x) * y % p, m / c.width, p) != 1) continue;
        allowed &= ~c.blocked;
        if (!allowed) break;
    }
    return allowed;
}

struct Axis {
    Word origin, step, factor, base;
    // Bit k admits quotient (origin + step*i)/factor congruent to k modulo 3.
    Word mask;
};

Axis axis(const Rule& r, Word allowed, bool column) {
    Word factor = column ? r.mx : r.my;
    Word own = column ? Column : Row;
    Word mask = r.common % 3 == 0 ? 6 : 7;
    if (allowed != Both && factor % 3 != 0) mask &= allowed == own ? 1 : 6;
    if (column) return {A / 2, 2, factor, 4, mask};
    return {B, 4, factor, (r.p - 1) / 3, mask};
}

template<class Visit>
Word progression(const Axis& a, Word p, Visit visit) {
    Word start = first(a.origin, a.step, a.factor);
    if (start >= Side) return 0;
    Word classes = a.mask == 7 ? 1 : 3;
    Word stride = classes * a.factor;
    Word ratio = power(a.base, a.step * stride, p);
    Ratio advance(power(ratio, 4, p), p);
    Word count = 0;
    for (Word k = 0; k < classes; ++k) {
        Word i = start + k * a.factor;
        if (i >= Side) break;
        Word exponent = a.origin + a.step * i;
        if (!(a.mask & (1u << ((exponent / a.factor) % 3)))) continue;
        count += (Side - 1 - i) / stride + 1;
        // Four interleaved progressions keep independent multiplies in flight.
        Word x0 = power(a.base, exponent, p);
        Word x1 = Wide(x0) * ratio % p;
        Word x2 = Wide(x1) * ratio % p;
        Word x3 = Wide(x2) * ratio % p;
        while (i + 3 * stride < Side) {
            visit(i, x0);
            visit(i + stride, x1);
            visit(i + 2 * stride, x2);
            visit(i + 3 * stride, x3);
            i += 4 * stride;
            x0 = advance(x0);
            x1 = advance(x1);
            x2 = advance(x2);
            x3 = advance(x3);
        }
        if (i < Side) visit(i, x0);
        if (i + stride < Side) visit(i + stride, x1);
        if (i + 2 * stride < Side) visit(i + 2 * stride, x2);
    }
    return count;
}

struct Bucket {
    uint16_t link, tags;
};

struct Screen {
    std::array<Bucket, TableSize> buckets;
    std::array<uint16_t, Side> next;
    std::array<Word, Side> keys;
    Wide entries = 0, initial = 0, eliminated = 0;
    Word considered = 0, skipped = 0, partial = 0, best = 0, winner = 0;

    static Word tag(Word x) {
        return 1u << ((x / TableSize) & 15);
    }

    void apply(Rule r, Mask& rows, const std::vector<Cover>& rules) {
        Word i0 = first(A / 2, 2, r.mx), j0 = first(B, 4, r.my);
        if (i0 >= Side || j0 >= Side) return;
        ++considered;
        initial += (Side - 1 - i0) / r.mx + (Side - 1 - j0) / r.my + 2;
        Word allowed = uncovered(r, rules);
        if (!allowed) {
            ++skipped;
            return;
        }
        partial += allowed != branches(r);
        Word p = r.p;
        Axis x = axis(r, allowed, true), y = axis(r, allowed, false);
        buckets.fill({0, 0});
        entries += progression(x, p, [&](Word i, Word key) {
            Bucket& b = buckets[key % TableSize];
            keys[i] = key;
            next[i] = b.link;
            b.link = i + 1;
            b.tags |= tag(key);
        });
        Word hits = 0;
        entries += progression(y, p, [&](Word j, Word key) {
            const Bucket& b = buckets[key % TableSize];
            if (!(b.tags & tag(key))) return;
            for (Word link = b.link; link; link = next[link - 1]) {
                Word i = link - 1;
                if (keys[i] != key || !live(rows, i, j)) continue;
                // Recompute the original label directly, without the progression.
                Wide two = power(2, A + 4 * i, p), three = power(3, B + 4 * j, p);
                assert((two * three + 1) % p == 0);
                rows[(j * Side + i) >> 3] &= ~(1u << (i & 7));
                ++hits;
            }
        });
        eliminated += hits;
        if (hits > best) {
            best = hits;
            winner = p;
        }
    }

    void report(const char* stage, double start) const {
        std::cout << stage << " rules, covered, restricted, axis entries before/after "
                  << considered << ' ' << skipped << ' ' << partial << ' ' << initial
                  << ' ' << entries << "\nCleared, best, prime, CPU s "
                  << eliminated << ' ' << best << ' ' << winner << ' '
                  << seconds() - start << std::endl;
    }
};

bool selected(const Rule& r) {
    // At these primes 2 and 3 are cubes exactly when both adjusted orders
    // divide (p-1)/6. The adjustment only changes the two-parts.
    return (r.p % 36 == 7 || r.p % 36 == 31) && ((r.p - 1) / 6) % period(r) == 0;
}

int main(int argc, char** argv) {
    struct rlimit budget{35, 36};
    assert(setrlimit(RLIMIT_CPU, &budget) == 0 && argc == 2);
    std::string mode = argv[1];
    assert(mode == "build" || mode == "forward" || mode == "inverse");
    Mask rows(Side * Side / 8);
    std::ifstream file(mode == "build" ? "input.bits" : "base.bits", std::ios::binary);
    file.read(reinterpret_cast<char*>(rows.data()), rows.size());
    assert(file.good());
    Catalog catalog(Upper);
    auto rules = covers(catalog);
    std::cout << "Trial primes, earlier projections, catalog CPU s " << catalog.checked
              << ' ' << rules.size() << ' ' << seconds() << std::endl;
    if (mode == "build") {
        std::ofstream checks("covers.txt");
        for (const auto& c : rules) {
            checks << c.prime << ' ' << c.width << ' ' << c.u << ' ' << c.v
                   << ' ' << c.blocked << '\n';
        }
        assert(checks.good());
        Match small;
        for (auto r : catalog.prior) small.apply(r, rows, false);
        save("old.bits", rows);
        Screen low;
        double start = seconds();
        for (auto r : catalog.fresh) if (r.p <= Lower) low.apply(r, rows, rules);
        low.report("Complete to 2^24", start);
        save("low.bits", rows);
        Screen extra;
        start = seconds();
        for (auto r : catalog.fresh) {
            if (r.p > Lower && selected(r)) extra.apply(r, rows, rules);
        }
        extra.report("Selective", start);
        save("base.bits", rows);
        return 0;
    }
    Screen screen;
    Match reference;
    reference.inverse = true;
    double start = seconds();
    for (auto r : catalog.fresh) {
        if (r.p <= Lower || selected(r)) continue;
        if (mode == "forward") screen.apply(r, rows, rules);
        else reference.apply(r, rows, true);
    }
    if (mode == "forward") screen.report("Complete to 2^26", start);
    else {
        assert(reference.removals == reference.verifications);
        std::cout << "Reference verified, best, prime, axis entries, CPU s "
                  << reference.removals << ' ' << reference.best << ' ' << reference.divisor
                  << ' ' << reference.positions << ' ' << seconds() - start << std::endl;
    }
    save(mode == "forward" ? "forward.bits" : "inverse.bits", rows);
}
