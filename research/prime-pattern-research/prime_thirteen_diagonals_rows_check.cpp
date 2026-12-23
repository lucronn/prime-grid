// Independent row-transfer census. The two colors are synchronized every
// row, so neither full checkerboard nor its row-count vectors are listed.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <vector>

using Count = std::uint64_t;
using Hist = std::array<Count,14>;
using Quotas = std::array<unsigned char,26>;
using Pair = std::uint64_t;
struct QuotaHash {
    std::size_t operator()(const Quotas& q) const {
        std::size_t h = 0;
        for (int n : q) h = h*17+n;
        return h;
    }
};

struct Arc {
    int count;
    int mid;
    int next;
};
using Node = std::vector<Arc>;
struct Profile {
    std::array<int,13> rows{};
    Quotas target[2]{};
    Profile() {
        // Prime truth is used only to form the observations.
        for(int r=0; r<13; ++r) for(int j=0; j<13; ++j) {
            const int n = 14'933'617 + r*30'030+j;
            int k = 2;
            while(k*k<=n && n%k) ++k;
            if (k*k<=n) continue;
            ++rows[r];
            auto& q = target[(r+j)%2];
            ++q[(r+j)/2];
            ++q[13+(r+12-j)/2];
        }
    }
};

// Build one automaton per color. A node is a nonempty set of ways to
// finish the rows given the current 26 outstanding diagonal quotas.
struct Machine {
    const Profile& profile;
    const int color;
    std::array<std::unordered_map<Quotas,int,QuotaHash>,13> cache;
    std::vector<Node> nodes{Node{}};
    std::array<Quotas,14> capacity{};
    std::array<std::vector<int>,13> columns;
    int root;

    Machine(const Profile& p, int parity, unsigned allowed) : profile(p), color(parity) {
        for (int r=12; r>=0; --r) {
            capacity[r] = capacity[r+1];
            for (int j=0; j<13; ++j) {
                if ((r+j)%2 != color || !(allowed & (1u<<j))) continue;
                int a=(r+j)/2, b=13+(r+12-j)/2;
                if (!p.target[color][a] || !p.target[color][b]) continue;
                ++capacity[r][a];
                ++capacity[r][b];
                columns[r].push_back(j);
            }
        }
        root = build(0,p.target[color]);
        for (auto& old: cache) old.clear();
    }

    int build(int r, const Quotas& q) {
        for(int i=0; i<26; ++i) if (q[i]>capacity[r][i]) return -1;
        if (r==13) return 0;
        auto& known = cache[r];
        auto hit = known.find(q);
        if (hit != known.end()) return hit->second;
        Node arcs;
        auto choose = [&](auto&& self, Quotas& rem, int i, int count, int mid) -> void {
            if(i==int(columns[r].size())) {
                int end = build(r+1,rem);
                if(end>=0) arcs.push_back({count,mid,end});
                return;
            }
            int j=columns[r][i], a=(r+j)/2, b=13+(r+12-j)/2;
            if(rem[a]<=capacity[r+1][a] && rem[b]<=capacity[r+1][b])
                self(self,rem,i+1,count,mid);
            if(count==profile.rows[r] || !rem[a] || !rem[b]) return;
            --rem[a];
            --rem[b];
            self(self,rem,i+1,count+1,mid+(j==6));
            ++rem[b];
            ++rem[a];
        };
        Quotas rem=q;
        choose(choose,rem,0,0,0);
        int id = -1;
        if(!arcs.empty()) {
            id = int(nodes.size());
            nodes.push_back(std::move(arcs));
        }
        known.emplace(q,id);
        return id;
    }
};

Pair key(int a, int b) {
    return (Pair(a)<<32) | unsigned(b);
}

Hist count(const Profile& p, unsigned mask) {
    Machine a(p,0,mask), b(p,1,mask);
    if (a.root<0 || b.root<0) return {};
    std::unordered_map<Pair,Hist> now, later;
    now[key(a.root,b.root)][0]=1;
    for(int r=0; r<13; ++r) {
        later.clear();
        for(const auto& [pair,h] : now) {
            for(const auto& left : a.nodes[pair>>32]) {
                for(const auto& right : b.nodes[unsigned(pair)]) {
                    if(left.count+right.count != p.rows[r]) continue;
                    auto& next = later[key(left.next,right.next)];
                    const int shift = left.mid + right.mid;
                    assert(shift<=1);
                    for(int i=0; i<=r; ++i) {
                        Count& total = next[i+shift];
                        assert(total<=UINT64_MAX-h[i]);
                        total += h[i];
                    }
                }
            }
        }
        now.swap(later);
    }
    return now[key(0,0)];
}

void print(const char* name, const Hist& h) {
    std::cout << name << " total " << std::accumulate(h.begin(),h.end(),Count(0));
    for(auto n : h) std::cout << ' ' << n;
    std::cout << '\n';
}

int main() {
    Profile observations;
    print("all",count(observations,8191));
    // Forced corners require even columns and a missing nonzero class
    // modulo 3. Four top marks exclude the intersection of these masks.
    print("mod2",count(observations,0x1555));
    Hist both{};
    for(int excluded : {1,2}) {
        unsigned mask=0;
        for(int c=0; c<=12; c+=2) if(c%3!=excluded) mask|=1u<<c;
        auto part=count(observations,mask);
        for(int i=0; i<14; ++i) both[i]+=part[i];
    }
    print("mod2+3",both);
}
