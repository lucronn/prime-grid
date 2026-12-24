// Replay one shallow upper limit on identical raw signed edges in both arms.
#include "../eff-prime-search/quartet_pairs.h"
#include <algorithm>
#include <ctime>
#include <fstream>
#include <iostream>
#include <vector>

namespace {
using quartet_pairs::Clock;
using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
using quartet_pairs::require;
using Bytes = std::vector<uint8_t>;

struct Pair {
    Word x, y;
};

struct Row {
    Pair original;
    int output, begin, end;
};

struct Scale {
    Word value;
    int output;
};

struct Tag {
    int index, stripped;
};

struct Product {
    int left, right;
};

struct Rational {
    Word prime;
    int split;
};

// DAG nodes are one-based. Conjugation swaps the two split coordinates.
bool valid(int id, int count) {
    return id != 0 && id >= -count && id <= count;
}

struct Panel {
    std::vector<Row> rows;
    std::vector<Scale> scales;
    std::vector<Tag> tags;
    std::vector<Pair> generators;
    std::vector<Product> split_products, rational_products;
    std::vector<Rational> rational;
    int primes, reverse, edges;

    explicit Panel(std::istream& in) {
        int d, s, t, a, l, b, r;
        require(bool(in >> d >> s >> t >> a >> l >> b >> r >> primes >> reverse >> edges),
                "missing panel header");
        require(d > 0 && d <= 92951 && s > 0 && s <= 73267 && t > 0 && t <= 2*s &&
                a > 0 && a <= 1000000 && l >= 0 && l <= 1000000 &&
                b > 0 && b <= 134004 && r >= 0 && r <= 134004 &&
                edges >= d && edges <= 3532394 && primes > 0 && primes <= 628 &&
                (reverse == 0 || reverse == 1), "invalid panel dimensions");
        rows.resize(d);
        scales.resize(s);
        tags.resize(t);
        generators.resize(a);
        split_products.resize(l);
        rational.resize(b);
        rational_products.resize(r);
        Word sum = 0;
        for (auto& row : rows) {
            auto& base = row.original;
            require(bool(in >> base.x >> base.y >> row.output >> row.begin >> row.end) &&
                    base.x < (1UL << 25) && base.y < (1UL << 25) && valid(row.output, a+l) &&
                    0 <= row.begin && row.begin < row.end && row.end <= t, "direction row");
            sum += row.end-row.begin;
        }
        require(sum == Word(edges), "edge count mismatch");
        for (auto& scale : scales)
            require(bool(in >> scale.value >> scale.output) && scale.value > 0 &&
                    scale.value <= 134004 && scale.output > 0 && scale.output <= b+r, "scale");
        int previous = -1;
        for (auto& tag : tags) {
            require(bool(in >> tag.index >> tag.stripped) && tag.index >= 0 && tag.index < s &&
                    (tag.stripped == 0 || tag.stripped == 1), "scale tag");
            const int key = s*tag.stripped+tag.index;
            require(key > previous, "tags must be ordered by strip flag and scale index");
            previous = key;
        }
        for (const auto& row : rows) {
            const int strip = !(row.original.x & 1);
            require(tags[row.begin].stripped == strip && tags[row.end-1].stripped == strip,
                    "row uses the wrong tag range");
        }
        for (auto& g : generators)
            require(bool(in >> g.x >> g.y) && g.x < (1UL << 25) && g.y < (1UL << 25),
                    "split generator");
        int used = a;
        for (auto& p : split_products) {
            require(bool(in >> p.left >> p.right) && valid(p.left, used) && valid(p.right, used),
                    "invalid split reference");
            ++used;
        }
        for (auto& p : rational) {
            require(bool(in >> p.prime >> p.split) && p.prime >= 2 && p.prime <= 134004 &&
                    p.split >= 0 && p.split <= a, "scale basis");
            if (p.split) {
                const Pair g = generators[p.split-1];
                const Word x = g.x*g.x, y = 2*g.y*g.y;
                require((x > y ? x-y : y-x) == p.prime, "incorrect shared norm");
            }
        }
        require(rational[0].prime == 2 && rational[0].split == 0, "missing ramified basis");
        used = b;
        for (auto& p : rational_products) {
            require(bool(in >> p.left >> p.right) && p.left > 0 && p.left <= used &&
                    p.right > 0 && p.right <= used, "invalid scale reference");
            ++used;
        }
    }
};

// Every value used in the join has the same factor 2^64 modulo q.
struct Field {
    const Word q;
    const ScaledProduct mul;
    const Word one, scale_squared, zeta, turn, rho;

    Field(Word q, Word root) : q(q), mul(q), one((Wide(1) << 64) % q),
        scale_squared(Wide(one)*one % q), zeta(encode(root)), turn(mul(zeta, zeta)),
        rho(sub(zeta, mul(turn, zeta))) {
        require(mul(turn, turn) == q-one && mul(rho, rho) == encode(2), "eighth root");
    }

    Word encode(Word x) const { return mul(x, scale_squared); }
    Word sub(Word x, Word y) const { return x < y ? q+x-y : x-y; }

    Word power(Word x, int count) const {
        for (int j = 0; j < count; ++j) x = mul(x, x);
        return x;
    }

    Pair embeddings(Pair base) const {
        const Word a = encode(base.x), b = mul(encode(base.y), rho);
        Word x = a+b < q ? a+b : a+b-q;
        Word y = sub(a, b);
        for (int j = 0; j < 22; ++j) {
            x = mul(x, x);
            y = mul(y, y);
        }
        return {x, y};
    }

    // Invert nodes 1 through n in place, using a separate prefix buffer.
    void invert(std::vector<Word>& nodes, std::vector<Word>& prefix, int n) const {
        prefix[1] = nodes[1];
        for (int j = 2; j <= n; ++j) prefix[j] = mul(prefix[j-1], nodes[j]);
        const Word exp = q-2;
        Word inv = prefix[n];
        for (int bit = 62-__builtin_clzl(exp); bit >= 0; --bit) {
            inv = mul(inv, inv);
            if ((exp >> bit) & 1) inv = mul(inv, prefix[n]);
        }
        require(mul(inv, prefix[n]) == one, "batch inverse");
        for (int j = n; j > 1; --j) {
            const Word next = mul(inv, nodes[j]);
            nodes[j] = mul(inv, prefix[j-1]);
            inv = next;
        }
        nodes[1] = inv;
    }
};

struct Work {
    std::vector<Pair> directions, keys, split, ordinary_keys;
    std::vector<Word> values, prefix;
    Bytes hits, live;

    Work(const Panel& p, bool shared) :
        directions(p.rows.size()), keys(p.tags.size()),
        split(shared ? 1+p.generators.size()+p.split_products.size() : 0),
        ordinary_keys(shared ? 0 : p.scales.size()),
        values(1+(shared ? p.rational.size()+p.rational_products.size() : p.scales.size())),
        prefix(1+(shared ? p.rational.size() : p.scales.size())), hits(p.edges), live(p.edges, 3) {}

    void direct(const Panel& p, const Field& f) {
        for (size_t j = 0; j < p.rows.size(); ++j)
            directions[j] = f.embeddings(p.rows[j].original);
        for (size_t j = 0; j < p.scales.size(); ++j) values[j+1] = f.encode(p.scales[j].value);
        f.invert(values, prefix, int(p.scales.size()));
        for (size_t j = 0; j < p.scales.size(); ++j) {
            const Word v = f.mul(f.zeta, f.power(values[j+1], 22));
            ordinary_keys[j] = {v, f.mul(v, f.turn)};
        }
        for (size_t j = 0; j < p.tags.size(); ++j) keys[j] = ordinary_keys[p.tags[j].index];
    }

    Pair node(int id) const {
        if (id > 0) return split[id];
        const Pair a = split[-id];
        return {a.y, a.x};
    }

    void shared(const Panel& p, const Field& f) {
        size_t next = 1;
        for (Pair g : p.generators) split[next++] = f.embeddings(g);
        for (const auto& op : p.split_products) {
            const Pair a = node(op.left), b = node(op.right);
            split[next++] = {f.mul(a.x, b.x), f.mul(a.y, b.y)};
        }
        for (size_t j = 0; j < p.rows.size(); ++j) directions[j] = node(p.rows[j].output);

        // A split generator of norm ±p already supplies p^(2^22) by
        // multiplication of its two powers. Keep 2^(2^21) for sqrt(2).
        values[1] = f.power(f.encode(2), 21);
        for (size_t j = 1; j < p.rational.size(); ++j) {
            const auto& base = p.rational[j];
            if (base.split) {
                const Pair both = split[base.split];
                values[j+1] = f.mul(both.x, both.y);
            } else {
                values[j+1] = f.power(f.encode(base.prime), 22);
            }
        }
        f.invert(values, prefix, int(p.rational.size()));
        const Word offsets[2] = {f.zeta, f.mul(f.zeta, values[1])};
        values[1] = f.mul(values[1], values[1]);
        next = p.rational.size()+1;
        for (const auto& op : p.rational_products) values[next++] = f.mul(values[op.left], values[op.right]);
        for (size_t j = 0; j < p.tags.size(); ++j) {
            const Tag tag = p.tags[j];
            const Word v = f.mul(offsets[tag.stripped], values[p.scales[tag.index].output]);
            keys[j] = {v, f.mul(v, f.turn)};
        }
    }

    void join(const Panel& p, Word q) {
        size_t position = 0;
        for (size_t j = 0; j < p.rows.size(); ++j) {
            const Pair a = directions[j];
            const Row& row = p.rows[j];
            // The sign bit index is embedding XOR quarter-turn XOR negation.
            // Accumulate both hits, even if either sign was already removed.
            for (int k = row.begin; k < row.end; ++k) {
                const Pair b = keys[k];
                const unsigned first = unsigned(a.x == b.x) | unsigned(a.x == q-b.y)
                                     | unsigned(a.y == b.y) | unsigned(a.y == q-b.x);
                const unsigned second = unsigned(a.x == b.y) | unsigned(a.x == q-b.x)
                                      | unsigned(a.y == b.x) | unsigned(a.y == q-b.y);
                const uint8_t mask = first | (second << 1);
                hits[position] = mask;
                live[position] &= ~mask;
                ++position;
            }
        }
        require(position == hits.size(), "join coverage");
    }
};

struct Timing {
    std::clock_t power_cpu, total_cpu;
    int64_t power_ns, total_ns;
};

Timing visit(const Panel& panel, Work& work, Word q, Word zeta, bool shared) {
    const auto cpu = std::clock();
    const auto wall = Clock::now();
    const Field field(q, zeta);
    if (shared) work.shared(panel, field);
    else work.direct(panel, field);
    const auto lists = Clock::now();
    const auto list_cpu = std::clock();
    work.join(panel, q);
    const auto finish = Clock::now();
    const auto end_cpu = std::clock();
    using Nanoseconds = std::chrono::nanoseconds;
    return {list_cpu-cpu, end_cpu-cpu,
            std::chrono::duration_cast<Nanoseconds>(lists-wall).count(),
            std::chrono::duration_cast<Nanoseconds>(finish-wall).count()};
}

Word count_signs(const Bytes& flags) {
    Word count = 0;
    for (uint8_t x : flags) count += (x & 1)+(x >> 1);
    return count;
}
} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 3, "usage: joint panel.txt survivors.bin");
        std::ifstream input(argv[1]);
        Panel panel(input);
        Work direct(panel, false), shared(panel, true);
        std::cout << "clock " << CLOCKS_PER_SEC << '\n';
        for (int j = 0; j < panel.primes; ++j) {
            Word q, zeta;
            require(bool(input >> q >> zeta) && q > (1UL << 25) && q < (1UL << 38) &&
                    q % (1UL << 25) == 1 && zeta > 0 && zeta < q, "invalid prime or root");
            std::array<Timing, 2> times;
            for (int order = 0; order < 2; ++order) {
                const int mode = (j+panel.reverse+order) & 1;
                times[mode] = visit(panel, mode ? shared : direct, q, zeta, mode);
            }
            require(direct.hits == shared.hits && direct.live == shared.live, "signed comparison failed");
            std::cout << "scan " << q << ' ' << count_signs(direct.hits) << ' ' << count_signs(direct.live);
            for (const auto& t : times)
                std::cout << ' ' << t.power_cpu << ' ' << t.power_ns << ' ' << t.total_cpu << ' ' << t.total_ns;
            std::cout << '\n';
        }
        input >> std::ws;
        require(input.eof(), "trailing data in panel");
        std::ofstream output(argv[2], std::ios::binary);
        output.write(reinterpret_cast<const char*>(shared.live.data()), shared.live.size());
        output.close();
        require(bool(output), "writing survivor mask failed");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
