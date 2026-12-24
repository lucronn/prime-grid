// Independent graph enumeration for the six output multipliers.
// Build with clang++ -O3 -std=c++17. Pass --tuples for bare lexicographic rows.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error Keep all arithmetic and graph checks enabled
#endif

namespace {
using I = std::int64_t;
using Vector = std::array<int, 6>;
constexpr int cap = 2615;
constexpr I M = 1 << 18;
constexpr I inputs[]{1085276161, 1083703297, 1074266113, 1056440321, 1053818881};
constexpr I outputs[]{1103626241, 1102053377, 1099431937, 1095761921, 1092616193, 1091043329};

int bit(int i) { return 1 << i; }
int count(int mask) { return __builtin_popcount(unsigned(mask)); }
int size(const Vector& v) { return std::accumulate(v.begin(), v.end(), 0); }

void print(const Vector& v) {
    for (int i = 0; i < 6; ++i) std::cout << (i ? " " : "") << v[i];
    std::cout << '\n';
}

// The exact scoring path uses C_i = product of all q except q_i, reduced
// directly in the destination field. Multiply all six coordinates by M.
struct Weights {
    I scaled[5][6][6]{};

    Weights() {
        for (int f = 0; f < 5; ++f) {
            I p = inputs[f];
            I c[6]{};
            for (int i = 0; i < 6; ++i) {
                c[i] = 1;
                for (int j = 0; j < 6; ++j)
                    if (i != j) c[i] = c[i]*outputs[j]%p;
            }
            for (int h = 0; h < 6; ++h) {
                I head = M*c[h]%p;
                for (int i = 0; i < 6; ++i) {
                    if (i == h) continue;
                    I w = (c[h]-c[i]+p)%p;
                    assert(w);
                    scaled[f][h][i] = w;
                    for (int v = 1; v <= cap; ++v) {
                        I weight = w*v%p;
                        assert(weight != head && weight != p-head);
                    }
                }
            }
        }
    }

    // A subset of tails can be partitioned into singletons, signed pairs
    // with coefficients 1,1 or 1,2, and triples of equal magnitudes.
    int score(const Vector& v) const {
        int total = 0;
        for (int f = 0; f < 5; ++f) {
            I p = inputs[f];
            int best = 0;
            for (int h = 0; h < 6; ++h) {
                I mag[6]{};
                std::vector<int> groups;
                for (int i = 0; i < 6; ++i) {
                    if (!v[i] || i == h) continue;
                    I w = v[i]*scaled[f][h][i]%p;
                    mag[i] = std::min(w, p-w);
                    for (int j = 0; j < i; ++j) {
                        if (!mag[j]) continue;
                        I a = mag[i], b = mag[j];
                        if (a == b || std::min(2*a,p-2*a) == b || std::min(2*b,p-2*b) == a)
                            groups.push_back(bit(i)|bit(j));
                        if (a != b) continue;
                        for (int k = 0; k < j; ++k)
                            if (mag[k] == a) groups.push_back(bit(i)|bit(j)|bit(k));
                    }
                }
                for (int a : groups) {
                    best = std::max(best, count(a)-1);
                    for (int b : groups)
                        if (!(a&b)) best = std::max(best, count(a|b)-2);
                }
            }
            total += best;
        }
        return total;
    }
};

struct Edge {
    int slot, value;
    int field, pivot;
    int endpoints, center;
};

// The canonical two savings for a signed triple are its two edges
// from the lowest numbered vertex. Any subset of these edges is legal.
// A doubled pair is complete as soon as its one edge is chosen.
struct Color {
    int pivot = -1;
    int used = 0;
    int open = 0;

    bool add(const Edge& edge) {
        if (pivot >= 0 && pivot != edge.pivot) return false;
        int overlap = used & edge.endpoints;
        if (overlap && !(overlap == edge.center && (open & overlap))) return false;
        pivot = edge.pivot;
        used |= edge.endpoints;
        open ^= edge.center;
        return true;
    }
};
using Colors = std::array<Color, 5>;

struct Graph {
    std::array<std::vector<std::vector<Edge>>, 6> neighbors;
    std::array<std::set<Vector>, 64> candidates;
    std::array<I, 7> visits{};
    std::array<bool, 64> cyclic{};
    int edge_count = 0;
    Vector chosen{};
    // Each of 15 slot pairs has at most 5 fields times 4 pivots.
    std::array<Edge, 300> induced{};

    explicit Graph(const Weights& weights) {
        for (auto& slot : neighbors) slot.resize(cap+1);
        // A legal edge at i,j forces v_i/v_j to equal
        // a |q_j-q_h| (q_i-p) / (b |q_i-q_h| (q_j-p)).
        // The two products in the lifted congruence are tiny after
        // removing the common powers of two, so no wrap is possible.
        for (int f = 0; f < 5; ++f) for (int h = 0; h < 6; ++h) {
            I p = inputs[f];
            for (int i = 0; i < 6; ++i) for (int j = i+1; j < 6; ++j) {
                if (i == h || j == h) continue;
                assert((outputs[i]-p)%(2*M) == 0 && (outputs[j]-p)%(2*M) == 0);
                assert((outputs[i]-outputs[h])%(2*M) == 0);
                assert((outputs[j]-outputs[h])%(2*M) == 0);
                I x = std::abs(outputs[j]-outputs[h])/(2*M) * ((outputs[i]-p)/(2*M));
                I y = std::abs(outputs[i]-outputs[h])/(2*M) * ((outputs[j]-p)/(2*M));
                assert(x && y && 2*cap*(x+y) < p);
                for (int a : {1,2}) for (int b : {1,2}) {
                    if (a == 2 && b == 2) continue;
                    I g = std::gcd(a*x, b*y);
                    int u = int(a*x/g), v = int(b*y/g);
                    I left = b*u*weights.scaled[f][h][i]%p;
                    I right = a*v*weights.scaled[f][h][j]%p;
                    assert(left == right || left+right == p);
                    int center = a == b ? bit(i) : 0;
                    for (int k = 1; k*(u+v) <= cap-4; ++k) {
                        int endpoints = bit(i)|bit(j);
                        neighbors[i][k*u].push_back({j,k*v,f,h,endpoints,center});
                        neighbors[j][k*v].push_back({i,k*u,f,h,endpoints,center});
                        ++edge_count;
                    }
                }
            }
        }
    }

    int append(int i, int used, int n) {
        for (const auto& edge : neighbors[i][chosen[i]]) {
            if ((used & bit(edge.slot)) && chosen[edge.slot] == edge.value) {
                assert(n < int(induced.size()));
                induced[n++] = edge;
            }
        }
        return n;
    }

    // The selected cycle and one tree edge per new vertex give exactly
    // as many edges as vertices. An excess requires a further legal chord.
    // Every connected schedule containing this cycle admits such a growth
    // order. Explore all orders and deduplicate their primitive rays.
    void extend(int mask, int total, const Colors& colors, int n) {
        ++visits[count(mask)];
        cyclic[mask] = true;
        for (int k = 0; k < n; ++k) {
            const auto& edge = induced[k];
            Color color = colors[edge.field];
            if (!color.add(edge)) continue;
            int g = 0;
            for (int v : chosen) g = std::gcd(g, v);
            Vector ray{};
            for (int i = 0; i < 6; ++i) ray[i] = chosen[i]/g;
            candidates[mask].insert(ray);
            break;
        }
        if (mask == 63) return;
        for (int i = 0; i < 6; ++i) {
            if (!chosen[i]) continue;
            for (const auto& edge : neighbors[i][chosen[i]]) {
                int j = edge.slot;
                if (chosen[j] || total+edge.value+5-count(mask) > cap) continue;
                Colors next = colors;
                if (!next[edge.field].add(edge)) continue;
                chosen[j] = edge.value;
                extend(mask|bit(j), total+edge.value, next, append(j,mask,n));
                chosen[j] = 0;
            }
        }
    }

    // Every connected multigraph on at most six vertices with e>v
    // contains a cycle of length 2, 3 or 4. Otherwise the e edges and
    // all two-step paths have pairwise different unordered endpoints.
    void path(int root, int second, int last, int mask, int total, const Colors& colors) {
        int length = count(mask);
        for (const auto& edge : neighbors[last][chosen[last]]) {
            int j = edge.slot;
            if (j == root) {
                if (chosen[root] != edge.value || (length > 2 && second > last)) continue;
                Colors next = colors;
                if (!next[edge.field].add(edge)) continue;
                int n = 0;
                for (int i = 0; i < 6; ++i)
                    if (chosen[i]) n = append(i, mask&(bit(i)-1), n);
                extend(mask, total, next, n);
            } else if (length < 4 && j > root && !chosen[j] && total+edge.value+5-length <= cap) {
                Colors next = colors;
                if (!next[edge.field].add(edge)) continue;
                chosen[j] = edge.value;
                path(root, length == 1 ? j : second, j, mask|bit(j), total+edge.value, next);
                chosen[j] = 0;
            }
        }
    }

    void search() {
        for (int i = 0; i < 6; ++i) {
            for (int v = 1; v <= cap-5; ++v) {
                if (neighbors[i][v].size() < 2) continue;
                chosen[i] = v;
                path(i, -1, i, bit(i), v, Colors{});
                chosen[i] = 0;
            }
        }
    }
};

} // namespace

int main(int argc, char** argv) {
    const bool tuples = argc == 2 && std::string_view(argv[1]) == "--tuples";
    if (argc > 1 && !tuples) return 2;
    Weights weights;
    assert(weights.score({1,1,1,1,1,1}) == 1);
    assert(weights.score({19,16,9,2,1,1}) == 6);
    assert(weights.score({20,115,198,40,55,44}) == 7);
    assert(weights.score({19,115,198,40,55,44}) == 6);
    Graph graph(weights);
    graph.search();
    std::array<int,64> bounds{};
    std::set<Vector> winners;
    Vector best{};
    int optimum = 0;
    for (int mask = 1; mask < 64; ++mask) {
        int n = count(mask);
        // A connected component with at least as many edges as vertices
        // contains a cycle. For at most four vertices, all such cycles are
        // visited. At five or six, grant an undetected long cycle too.
        bounds[mask] = (n > 4 || graph.cyclic[mask]) ? n : n-1;
        for (const auto& v : graph.candidates[mask]) {
            int score = weights.score(v);
            assert(score > n);
            bounds[mask] = std::max(bounds[mask], score);
            if (mask == 63) {
                if (score < optimum) continue;
                if (score > optimum) {
                    winners.clear();
                    optimum = score;
                    best = v;
                }
                if (size(v) < size(best)) best = v;
                winners.insert(v);
            }
        }
        if (!tuples && !graph.candidates[mask].empty())
            std::cout << "Slots, excess rays, score ceiling " << mask << ' '
                      << graph.candidates[mask].size() << ' ' << bounds[mask] << '\n';
    }
    int disconnected = 0;
    // Split every disconnected graph of groups into connected components.
    // Relax field conflicts between components to get a safe upper bound.
    std::array<int,64> partition{};
    for (int mask = 1; mask < 64; ++mask) {
        partition[mask] = bounds[mask];
        for (int sub = (mask-1)&mask; sub; sub = (sub-1)&mask) {
            int both = partition[sub]+partition[mask^sub];
            if (mask == 63) disconnected = std::max(disconnected, both);
            partition[mask] = std::max(partition[mask], both);
        }
    }
    assert(disconnected == 6 && optimum == 7 && winners.size() == 151);
    assert((best == Vector{20,115,198,40,55,44}));
    if (!tuples) {
        std::cout << "Edge count " << graph.edge_count << "\nVisits by component size";
        for (auto n : graph.visits) std::cout << ' ' << n;
        std::cout << "\nDisconnected ceiling " << disconnected
                  << "\nOptimum, vectors, minimum sum " << optimum << ' ' << winners.size()
                  << ' ' << size(best) << '\n';
        print(best);
    }
    if (tuples) for (const auto& v : winners) print(v);
}
