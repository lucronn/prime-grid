// Cost search for fixed-endpoint, signed root scalings of a prime-test transform.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

namespace {
constexpr int order = 1 << 18;
constexpr int mask = order - 1;
using Vector = std::vector<int>;
struct Arc {
    int target;
    int label;
    int edge;
};

int reverse(int x, int bits) {
    int y = 0;
    while (bits--) {
        y = y*2 + x%2;
        x /= 2;
    }
    return y;
}

// One connected problem for each offset parity. Node 0 fixes both endpoints.
// Every free phase is attached to 0 by a tree of satisfied constraints.
class Search {
    int levels, width, nodes, edges = 0;
    std::mt19937 random;
    std::vector<std::vector<Arc>> graph;
    Vector parent, phase, marked, branch, frequency, labels;
    int generation = 0;
    std::vector<std::pair<int,Arc>> boundary;

    void connect(int a, int b, int label) {
        graph[a].push_back({b, label & mask, edges});
        graph[b].push_back({a, -label & mask, edges});
        ++edges;
    }

    // A uniform translation preserves all internal differences. Every boundary
    // link votes for the unique translation that would make it cost zero.
    int move(int seed, double temperature) {
        ++generation;
        branch.clear();
        branch.push_back(seed);
        marked[seed] = generation;
        for (size_t i=0; i<branch.size(); ++i) {
            const int v = branch[i];
            for (Arc arc : graph[v]) {
                if (parent[arc.target] == arc.edge) {
                    marked[arc.target] = generation;
                    branch.push_back(arc.target);
                }
            }
        }
        boundary.clear();
        labels.clear();
        for (int v : branch) {
            for (Arc arc : graph[v]) {
                if (marked[arc.target] == generation) continue;
                int shift = (phase[arc.target]-phase[v]-arc.label) & mask;
                if (frequency[shift]++ == 0) labels.push_back(shift);
                boundary.push_back({v, arc});
            }
        }
        assert(frequency[0] > 0);
        int shift = 0;
        if (temperature > 0 && random() % 3 == 0) {
            shift = labels[random()%labels.size()];
        } else {
            int ties = 0;
            for (int label : labels) {
                if (frequency[label] > frequency[shift]) {
                    shift = label;
                    ties = 1;
                } else if (frequency[label] == frequency[shift] && random()%++ties == 0) {
                    shift = label;
                }
            }
        }
        const int loss = frequency[0]-frequency[shift];
        const int which = random()%frequency[shift];
        for (int label : labels) frequency[label] = 0;
        if (loss > 0 && (temperature <= 0 || random() >= std::exp(-loss/temperature)*random.max())) {
            return 0;
        }
        if (shift) {
            for (int v : branch) phase[v] = (phase[v]+shift) & mask;
        }
        int remaining = which;
        for (auto [v,arc] : boundary) {
            if (((phase[v]+arc.label) & mask) != phase[arc.target] || remaining-- > 0) continue;
            // Orient the unique path from the new attachment back to the cut.
            int link = arc.edge;
            while (v != seed) {
                const int old = parent[v];
                parent[v] = link;
                link = old;
                for (Arc a : graph[v]) {
                    if (a.edge == old) {
                        v = a.target;
                        break;
                    }
                }
            }
            parent[v] = link;
            return loss;
        }
        std::abort();
    }

public:
    Search(int depth, int parity)
        : levels(depth), width(1 << (depth-2)), nodes(1+(depth-1)*width),
          random(20261221+parity+depth*16), graph(nodes), parent(nodes,-1),
          phase(nodes), marked(nodes), frequency(order) {
        Vector prev(4*width), next(4*width);
        for (int layer=0; layer<levels; ++layer) {
            const int stride = 2*width >> layer;
            for (int pair=0; pair<2*width; ++pair) {
                const int group = pair/stride;
                int i = group*2*stride + pair%stride;
                int j = i+stride;
                const int root = stride + reverse(group,layer)*(order >> layer);
                const int v = layer+1==levels ? 0 : 1+layer*width + pair/2;
                next[i] = next[j] = v;
                if (i%2==parity) {
                    if (v) parent[v] = edges;
                    connect(prev[i],v,0);
                }
                if (j%2==parity) connect(prev[j],v,-root);
            }
            prev.swap(next);
        }
        for (int v=1; v<nodes; ++v) assert(graph[v].size()==4 && parent[v]>=0);
    }

    int cost(const Vector& assignment) const {
        int twice = 0;
        for (int v=0; v<nodes; ++v) {
            for (Arc arc : graph[v]) {
                twice += ((assignment[v]+arc.label)&mask) != assignment[arc.target];
            }
        }
        return twice/2;
    }

    Vector run(int sweeps) {
        int current = cost(phase), best = current;
        Vector solution = phase;
        for (int iteration=0; iteration<sweeps; ++iteration) {
            const double t = 0.62*std::max(0.,1.-(iteration%100)/85.);
            for (int step=1; step<nodes; ++step) {
                current += move(1+random()%(nodes-1), t);
                if (current < best) {
                    solution = phase;
                    best = current;
                }
            }
        }
        assert(cost(phase)==current && cost(solution)==best && solution[0]==0);
        return solution;
    }
};

// At offset t, z-t is fixed modulo 2M/N along every zero-cost edge.
// Since 2M/N >= N at the search order, a uniquely remembers the input
// index (including the zero at the output). Preserve this decomposition
// when moving the schedule to any other valid start in the transform.
int transfer(int z, int t, int n, int target) {
    const int spacing = 2*order/n;
    const int a = (t-z)&(spacing-1);
    assert(a<n);
    const int b = (z-t+a)/spacing;
    assert(z == t-a+b*spacing);
    return (t-a+b*(2*target/n)) & (target-1);
}

// Replay by wire rather than graph edges. Count unweighted and double
// butterflies as well as scalar products, including both boundaries.
void audit(int depth, const Vector& left, const Vector& right, int expected) {
    const int n = 1 << depth;
    int least = expected;
    for (int m=n; m<=order; m*=2) {
        int counts[3] = {};
        Vector tags(n);
        for (int layer=0; layer<depth; ++layer) {
            const int s = n >> (layer+1);
            for (int i=0; i<n; ++i) {
                if (i&s) continue;
                const int t = i%s;
                const int group = i/(2*s);
                const int pair = group*s+t;
                const int index = 1+layer*(n/4)+pair/2;
                const int z = s==1 ? 0 : (t%2 ? right[index] : left[index]);
                const int moved = transfer(z,t,n,m);
                const int root = s+reverse(group,layer)*(m>>layer);
                const int weighted = (moved!=tags[i]) + (((moved+root)&(m-1))!=tags[i+s]);
                ++counts[weighted];
                tags[i] = tags[i+s] = moved;
            }
        }
        for (int tag : tags) assert(tag==0);
        assert(counts[0]+counts[1]+counts[2]==n*depth/2);
        int cost = counts[1]+2*counts[2];
        assert(cost<=expected);
        least = std::min(least,cost);
        if (m==order) {
            assert(cost==expected);
            std::cerr << "k " << depth << " minimum-maximum " << least << '-' << cost
                      << " counts 0/1/2 " << counts[0] << ' ' << counts[1] << ' ' << counts[2] << '\n';
        }
    }
}

void solve(int depth, int sweeps) {
    Search even(depth,0), odd(depth,1);
    const Vector left = even.run(sweeps), right = odd.run(sweeps);
    int n = 1 << depth;
    audit(depth,left,right,even.cost(left)+odd.cost(right));
    std::cout << "levels " << depth << " even " << even.cost(left) << " odd " << odd.cost(right)
              << " total " << even.cost(left)+odd.cost(right) << " of " << depth*n/2 << '\n';
    for (int d=0; d<depth-1; ++d) {
        for (int a=0; a<n/4; ++a) {
            int i = 1+d*(n/4)+a;
            std::cout << left[i] << ' ' << right[i] << ' ';
        }
        std::cout << '\n';
    }
    std::cout.flush();
}
} // namespace

int main(int argc,char** argv) {
    const int last = argc>1 ? std::atoi(argv[1]) : 7;
    const int sweeps = argc>2 ? std::atoi(argv[2]) : 2000;
    if (last<4 || last>9 || sweeps<=0 || sweeps>100000) return 2;
    for (int depth=4; depth<=last; ++depth) solve(depth,sweeps);
}
