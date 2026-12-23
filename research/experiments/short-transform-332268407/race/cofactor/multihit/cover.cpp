// Select differences of powers for the saved P-1 bounds.  An edge contains
// all target prime orders dividing (kD)^degree - b^degree.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;

constexpr int lower = 10000, upper = 160000;

vector<int> primeOrders() {
    vector<bool> composite(upper+1);
    vector<int> primes;
    for (int q=2; q<=upper; ++q) {
        if (composite[q]) continue;
        for (int i=2*q; i<=upper; i+=q) composite[i]=true;
        if (q>lower) primes.push_back(q);
    }
    return primes;
}

int power(int64_t base, int e, int r) {
    int64_t x=1;
    while (e) {
        if (e&1) x=x*base%r;
        e>>=1;
        base=base*base%r;
    }
    return static_cast<int>(x);
}

vector<int> roots(int r, int degree) {
    const int n=gcd(degree,r-1);
    // Raise a field element into the subgroup of n-th roots, and retain
    // the first generator of that subgroup. The largest n here is 12.
    for (int i=2; i<r; ++i) {
        int64_t g=power(i,(r-1)/n,r);
        vector<int> result{1};
        for (int v=g; v!=1; v=v*g%r) result.push_back(v);
        if ((int)result.size()==n) {
            sort(result.begin(),result.end());
            if (adjacent_find(result.begin(),result.end())!=result.end())
                throw runtime_error("duplicate root");
            for (int z : result)
                if (power(z,degree,r)!=1) throw runtime_error("invalid root");
            return result;
        }
    }
    throw runtime_error("missing cyclic subgroup");
}

struct Plan {
    int d, degree, slots, first, last;
    vector<int> babies;
    vector<vector<int>> edges;
    vector<vector<int>> options;

    Plan(const vector<int>& orders, int d, int degree, int slots,
         const vector<vector<int>>& rootsByOrder):
            d(d),degree(degree),slots(slots),
            first((lower+1+d/2)/d), last((upper+d/2)/d),
            options(orders.size()) {
        for (int j=1; (int)babies.size()<slots; ++j)
            if (gcd(d,j)==1) babies.push_back(j);
        edges.resize((last-first+1)*slots);
        if (last>=orders.front() || babies.back()>=orders.front())
            throw runtime_error("multiple or singular solutions possible");
        for (int i=0; i<(int)orders.size(); ++i) {
            const int r=orders[i];
            const int64_t inverse=power(d,r-2,r);
            if (d*inverse%r!=1) throw runtime_error("invalid wheel inverse");
            for (int root : rootsByOrder[i]) {
                int64_t slope=root*inverse%r;
                for (int j=0; j<slots; ++j) {
                    // k < r, so the congruence has at most one solution.
                    int k=slope*babies[j]%r;
                    if (k<first || k>last) continue;
                    int id=(k-first)*slots+j;
                    edges[id].push_back(i);
                    options[i].push_back(id);
                }
            }
            if (options[i].empty()) throw runtime_error("wheel too wide");
        }
    }
};

// First pack differences covering three or more orders. Then augment the
// remaining pairs along alternating paths. The schedule is feasible, with
// no claim of minimum set cover or maximum matching.
struct Cover {
    const Plan& plan;
    vector<int> jobs, partner, edgeOf, seen;
    vector<bool> used;
    int stamp=0, triples=0, excess=0;

    explicit Cover(const Plan& plan):
        plan(plan),partner(plan.options.size(),-1),edgeOf(plan.options.size(),-1),
        seen(plan.options.size()),used(plan.options.size()) {}

    void pack() {
        vector<int> order;
        vector<int> score(plan.edges.size());
        for (int id=0; id<(int)plan.edges.size(); ++id) {
            const auto& e=plan.edges[id];
            if (e.size()<3) continue;
            order.push_back(id);
            for (int v : e) score[id]+=100000/plan.options[v].size();
        }
        sort(order.begin(),order.end(),[&](int a, int b) {
            return score[a]!=score[b] ? score[a]>score[b] : a<b;
        });
        int maximum=2;
        for (int id : order) maximum=max(maximum,(int)plan.edges[id].size());
        for (int n=maximum; n>=3; --n) {
            for (int id : order) {
                const auto& e=plan.edges[id];
                if ((int)e.size()<n) continue;
                int free=count_if(e.begin(),e.end(),[&](int v){return !used[v];});
                if (free!=n) continue;
                jobs.push_back(id);
                ++triples;
                excess+=n-2;
                for (int v : e) used[v]=true;
            }
        }
    }

    bool augment(int v, int depth) {
        seen[v]=stamp;
        for (int id : plan.options[v]) {
            for (int w : plan.edges[id]) {
                if (used[w] || seen[w]==stamp) continue;
                int u=partner[w];
                if (u!=-1) {
                    if (!depth || seen[u]==stamp) continue;
                    seen[w]=stamp;
                    if (!augment(u,depth-1)) continue;
                }
                partner[v]=w;
                partner[w]=v;
                edgeOf[v]=edgeOf[w]=id;
                return true;
            }
        }
        return false;
    }

    void finish() {
        vector<int> order;
        for (int i=0; i<(int)used.size(); ++i)
            if (!used[i]) order.push_back(i);
        stable_sort(order.begin(),order.end(),[&](int a,int b){
            return plan.options[a].size()<plan.options[b].size();
        });
        for (int depth : {0,1,3,7,16}) {
            for (int v : order) {
                if (partner[v]<0) {
                    ++stamp;
                    augment(v,depth);
                }
            }
        }
        for (int v : order) {
            int w=partner[v];
            if (w>=0 && (partner[w]!=v || edgeOf[w]!=edgeOf[v]))
                throw runtime_error("nonreciprocal matching");
            if (w>v) jobs.push_back(edgeOf[v]);
            if (w<0) jobs.push_back(plan.options[v].front());
        }
        sort(jobs.begin(),jobs.end());
        jobs.erase(unique(jobs.begin(),jobs.end()),jobs.end());
        vector<bool> covered(used.size());
        for (int id : jobs)
            for (int v : plan.edges[id]) covered[v]=true;
        if (count(covered.begin(),covered.end(),false)) throw runtime_error("missing order");
    }

    // A feasible packing dual bounds every possible cover on the same grid.
    // No edge can receive more than one unit of combined order prices.
    int lowerBound() const {
        constexpr int unit=2520;
        vector<int> price(used.size(),unit);
        vector<int> slack(plan.edges.size(),unit);
        for (const auto& edge : plan.edges)
            for (int v : edge) price[v]=min(price[v],unit/(int)edge.size());
        for (int v=0; v<(int)used.size(); ++v)
            for (int id : plan.options[v]) slack[id]-=price[v];
        for (int v=0; v<(int)used.size(); ++v) {
            int increment=unit;
            for (int id : plan.options[v]) increment=min(increment,slack[id]);
            price[v]+=increment;
            for (int id : plan.options[v]) slack[id]-=increment;
        }
        for (const auto& edge : plan.edges) {
            int total=0;
            for (int v : edge) total+=price[v];
            if (total>unit) throw runtime_error("infeasible dual");
        }
        return (accumulate(price.begin(),price.end(),0)+unit-1)/unit;
    }
};

int main() {
    const auto orders=primeOrders();
    if (orders.size()!=13454) throw runtime_error("wrong order range");
    for (int degree : {2,4,6,8,10,12}) {
        vector<vector<int>> rootsByOrder;
        for (int r : orders) rootsByOrder.push_back(roots(r,degree));
        for (int d : {150,180,210,270,300,330,390,420,462,510,546,570,630,660,690,714,780,798,840,924}) {
            // At most 117 large buffers including the giant and its differences.
            int slots=116-degree;
            int need=0;
            for (int j=1; j<d/2; ++j) need+=(gcd(j,d)==1);
            if (need>slots) continue;
            Plan plan(orders,d,degree,slots,rootsByOrder);
            Cover cover(plan);
            cover.pack();
            cover.finish();
            cout << degree << ' ' << d << ' ' << slots << ' ' << cover.triples
                 << ' ' << cover.excess << ' ' << cover.jobs.size() << ' ' << cover.lowerBound() << '\n';
            vector<int> witness(orders.size(),-1);
            int index=0;
            for (int id : cover.jobs) {
                cout << plan.first+id/slots << ' ' << plan.babies[id%slots] << ' ';
                for (int v : plan.edges[id]) witness[v]=index;
                ++index;
            }
            cout << '\n';
            for (int i : witness) cout << i << ' ';
            cout << '\n';
        }
    }
}
