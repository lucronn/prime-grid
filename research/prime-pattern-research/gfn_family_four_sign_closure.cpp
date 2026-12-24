// Integral directed cuts for the shared-power selection graph.
// Input: little-endian uint32 triples (tail, head, capacity). Source 0, sink 1.
// Output: one byte per vertex on the inclusion-minimal source side.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint32_t;
using Total = std::int64_t;
using Mask = std::vector<std::uint8_t>;
constexpr Word source = 0, sink = 1;
constexpr Word unseen = std::numeric_limits<Word>::max();

struct Edge {
    Word from, to, capacity;
};

struct Arc {
    Word to, back, residual;
};

static_assert(sizeof(Edge) == 12 && sizeof(Arc) == 12);

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

std::vector<Edge> read_graph(const char* path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    const std::streamoff bytes = file.tellg();
    require(bytes > 0 && bytes % sizeof(Edge) == 0, "Invalid or missing edge list");
    const auto count = bytes / sizeof(Edge);
    require(count <= unseen/2, "Too many arcs for 32-bit offsets");
    std::vector<Edge> edges(count);
    file.seekg(0);
    require(bool(file.read(reinterpret_cast<char*>(edges.data()), bytes)), "Truncated edge list");
#if __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
    for (auto& e : edges)
        e = {__builtin_bswap32(e.from), __builtin_bswap32(e.to), __builtin_bswap32(e.capacity)};
#endif
    return edges;
}

struct Result {
    Total flow, cut;
    Mask side;
};

// Dinic with a flat adjacency array. Insert forward arcs from the start
// and reverse arcs from the end of each row. Parallel edges, loops and
// antiparallel edges all retain their own residual pairs.
class Network {
    std::vector<Word> offset, cursor, level, path;
    std::vector<Arc> arcs;

    bool layer() {
        std::fill(level.begin(), level.end(), unseen);
        level[source] = 0;
        path[0] = source;
        Word head = 0, tail = 1;
        while (head < tail) {
            const Word u = path[head++];
            for (Word i = offset[u]; i < offset[u+1]; ++i) {
                const auto& edge = arcs[i];
                if (!edge.residual || level[edge.to] != unseen) continue;
                level[edge.to] = level[u]+1;
                // All levels strictly below the sink are already populated.
                if (edge.to == sink) return true;
                path[tail++] = edge.to;
            }
        }
        return false;
    }

    // The BFS workspace becomes the path stack. Each cursor advances at
    // most once per arc in a phase, including at high-degree scale nodes.
    Total blocking_flow() {
        std::copy_n(offset.begin(), cursor.size(), cursor.begin());
        Total total = 0;
        Word depth = 0;
        while (true) {
            const Word u = path[depth];
            if (u == sink) {
                Word amount = unseen;
                for (Word j = 0; j < depth; ++j)
                    amount = std::min(amount, arcs[cursor[path[j]]].residual);
                // Back up to the first saturated arc, retaining the usable prefix.
                for (Word j = depth; j > 0; --j) {
                    auto& edge = arcs[cursor[path[j-1]]];
                    edge.residual -= amount;
                    arcs[edge.back].residual += amount;
                    if (!edge.residual) depth = j-1;
                }
                total += amount;
                continue;
            }
            Word& i = cursor[u];
            while (i < offset[u+1]) {
                const auto& edge = arcs[i];
                if (edge.residual && level[edge.to] == level[u]+1) break;
                ++i;
            }
            if (i < offset[u+1]) {
                path[++depth] = arcs[i].to;
            } else {
                if (!depth) return total;
                level[u] = unseen;
                ++cursor[path[--depth]];
            }
        }
    }

public:
    explicit Network(const std::vector<Edge>& edges) {
        Word largest = sink;
        for (const auto& e : edges) largest = std::max({largest, e.from, e.to});
        require(largest < unseen-1 && edges.size() <= unseen/2, "Graph exceeds index limits");
        const Word n = largest+1;
        offset.resize(n+1);
        for (const auto& e : edges) {
            ++offset[e.from+1];
            ++offset[e.to+1];
        }
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        cursor.assign(offset.begin(), offset.end()-1);
        path.assign(offset.begin()+1, offset.end());
        level.resize(n);
        arcs.resize(2*edges.size());
        for (const auto& e : edges) {
            const Word i = cursor[e.from]++;
            const Word j = --path[e.to];
            arcs[i] = {e.to, j, e.capacity};
            arcs[j] = {e.from, i, 0};
        }
        require(path == cursor, "Invalid row offsets");
    }

    Result solve(const std::vector<Edge>& edges) {
        Total flow = 0;
        while (layer()) {
            const Total added = blocking_flow();
            require(added > 0, "Empty reachable phase");
            flow += added;
        }

        // Every minimum source side contains every vertex still reachable
        // from 0. The failed final BFS computes precisely their intersection.
        Mask side(level.size());
        for (Word i = 0; i < level.size(); ++i) side[i] = level[i] != unseen;
        require(side[source] && !side[sink], "Residual path to sink");
        std::vector<Total> balance(level.size());
        std::copy_n(offset.begin(), cursor.size(), cursor.begin());
        Total cut = 0;
        for (const auto& e : edges) {
            const Word i = cursor[e.from]++;
            const auto& forward = arcs[i];
            const auto& backward = arcs[forward.back];
            require(forward.to == e.to && backward.to == e.from && backward.back == i &&
                    Total(forward.residual)+backward.residual == e.capacity, "Invalid arc flow");
            balance[e.from] += backward.residual;
            balance[e.to] -= backward.residual;
            if (side[e.from] && !side[e.to]) cut += e.capacity;
        }
        require(balance[source] == flow && balance[sink] == -flow, "Endpoint flow mismatch");
        for (Word v = 2; v < balance.size(); ++v)
            require(!balance[v], "Flow conservation failed");
        require(flow == cut, "Flow and cut differ");
        return {flow, cut, std::move(side)};
    }
};

void check_tiny(const std::vector<Edge>& edges) {
    const auto result = Network(edges).solve(edges);
    const Word n = Word(result.side.size());
    const Word limit = 1u << n;
    Total best = std::numeric_limits<Total>::max();
    Word common = limit-1;
    for (Word mask = 1; mask < limit; mask += 4) {
        Total cost = 0;
        for (const auto& e : edges)
            if (((mask >> e.from) & 1) && !((mask >> e.to) & 1)) cost += e.capacity;
        if (cost < best) {
            best = cost;
            common = mask;
        } else if (cost == best) {
            common &= mask;
        }
    }
    require(result.cut == best, "Incorrect optimum");
    for (Word i = 0; i < n; ++i)
        require(result.side[i] == ((common >> i) & 1), "Incorrect minimum source side");
}

void self_test() {
    // All directed simple graphs on four labeled vertices.
    for (Word mask = 0; mask < 4096; ++mask) {
        std::vector<Edge> edges{{3, 3, 0}};
        Word bit = 1;
        for (Word u = 0; u < 4; ++u) {
            for (Word v = 0; v < 4; ++v) {
                if (u == v) continue;
                if (bit & mask) edges.push_back({u, v, 1});
                bit <<= 1;
            }
        }
        check_tiny(edges);
    }
    std::mt19937 rng(20261224);
    for (int trial = 0; trial < 512; ++trial) {
        const Word n = 3+rng()%7;
        std::vector<Edge> edges{{0, 2, 7}, {0, 2, 13}, {2, 1, 19}};
        for (Word i = 0; i < 4*n; ++i)
            edges.push_back({Word(rng()%n), Word(rng()%n), Word(rng()%20)});
        check_tiny(edges);
    }
    std::vector<Edge> wide;
    for (Word i = 0; i < 3; ++i) {
        wide.push_back({0, 2, 2000000000});
        wide.push_back({2, 1, 2000000000});
    }
    check_tiny(wide);
    std::cout << "4609 exhaustive cut and source-side checks passed\n";
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--test") {
            self_test();
            return 0;
        }
        require(argc == 3, "Usage: closure graph.bin side.bin or closure --test");
        const auto edges = read_graph(argv[1]);
        const auto result = Network(edges).solve(edges);
        std::ofstream out(argv[2], std::ios::binary);
        out.write(reinterpret_cast<const char*>(result.side.data()), result.side.size());
        out.close();
        require(bool(out), "Failed to write cut");
        std::cout << result.flow << ' ' << result.cut << ' ' << result.side.size()
                  << ' ' << edges.size() << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
