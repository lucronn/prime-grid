// Exact minimum of forward-dominated epochs under the 108-image live bound.
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>

namespace {
constexpr int fields = 22, tiles = 128, tasks = fields*tiles, cap = 108;
constexpr int epochs = 141, slots = 40, spare = epochs*slots-2*tasks;
static_assert(spare == 8);

struct State {
    int carried, inverses, forwards, empty;
    int price, parent;
};

void solve(int allowed) {
    std::vector<std::vector<State>> layers(epochs+allowed+1);
    layers[0].push_back({0,0,0,0,0,-1});
    // At a fixed layer these determine both completed column counts.
    std::vector<int> lookup((allowed+1)*(spare+1)*(tiles+1)*(cap+1), -1);
    long long transitions = 0;
    for (int step=0; step<epochs+allowed; ++step) {
        const auto& previous = layers[step];
        auto& next = layers[step+1];
        std::fill(lookup.begin(), lookup.end(), -1);
        for (int index=0; index<int(previous.size()); ++index) {
            const State& s = previous[index];
            const int used = (step-s.empty)*slots-s.inverses-s.forwards;
            assert(used >= 0 && used <= spare);
            for (int carry=0; carry<=1; ++carry) {
                const int done = s.carried+carry;
                if (done>tiles) continue;
                const int required = std::min(tasks, fields*done+11);
                if (carry && s.inverses<required) continue;
                if (done<tiles && epochs+allowed-step-1<tiles-done+1) continue;
                for (int empty=0; empty<=std::min(carry,allowed-s.empty); ++empty) {
                    const int holes = s.empty+empty;
                    if (step+1-holes>epochs) continue;
                    for (int miss=0; miss<=(empty ? 0 : spare-used); ++miss) {
                        const int width = empty ? 0 : slots-miss;
                        const int lower = std::max({0, s.inverses+width-tasks,
                                                   s.inverses+width-s.forwards-cap});
                        const int upper = std::min(width, fields*s.carried-s.forwards);
                        for (int f=lower; f<=upper; ++f) {
                            ++transitions;
                            const int forwards = s.forwards+f;
                            const int inverses = s.inverses+width-f;
                            const int waiting = fields*done-forwards;
                            assert(waiting>=0 && waiting<=cap);
                            const int key = ((holes*(spare+1)+used+miss)*(tiles+1)+done)*(cap+1)+waiting;
                            int& at = lookup[key];
                            const int price = s.price+(f>(carry ? 8 : 0));
                            State candidate{done,inverses,forwards,holes,price,index};
                            if (at<0) {
                                at = int(next.size());
                                next.push_back(candidate);
                            } else if (next[at].price>price) {
                                next[at] = candidate;
                            }
                        }
                    }
                }
            }
        }
    }
    int at = -1;
    const auto& final = layers.back();
    for (int i=0; i<int(final.size()); ++i) {
        const auto& s = final[i];
        if (s.carried==tiles && s.forwards==tasks && s.inverses==tasks && s.empty==allowed) {
            assert(at<0);
            at = i;
        }
    }
    assert(at>=0);
    const int optimum = final[at].price;
    std::printf("epochs %d price %d transitions %lld\n",epochs+allowed,optimum,transitions);
    std::vector<State> path;
    for (int step=epochs+allowed; step>0; --step) {
        const auto& s = layers[step][at];
        const auto& p = layers[step-1][s.parent];
        path.push_back({s.carried-p.carried,s.inverses-p.inverses,s.forwards-p.forwards,
                        s.empty-p.empty,s.price-p.price,-1});
        at = s.parent;
    }
    std::reverse(path.begin(),path.end());
    int inv=0, cars=0, fwd=0, price=0, peak=0;
    for (const State& s : path) {
        assert(s.inverses+s.forwards<=slots && fwd+s.forwards<=fields*cars);
        if (s.carried) assert(inv>=std::min(tasks, fields*(cars+1)+11));
        inv += s.inverses;
        peak = std::max(peak, inv-fwd);
        cars += s.carried;
        fwd += s.forwards;
        price += s.forwards>(s.carried ? 8 : 0);
        std::printf("%d %d %d\n",s.inverses,s.carried,s.forwards);
    }
    assert(inv==tasks && fwd==tasks && cars==tiles && price==optimum && peak<=cap);
}
}  // namespace

int main() {
    solve(0);
    solve(1);
}
