#include <random>
int main() {
    std::mt19937_64 rng(75);
    width = 65536;
    U queue_tests = 0;
    // Recreate arbitrary atomic reservation orders, including the dense
    // case in which a single reservation straddles two queue pages.
    for (U length : {1,15,31,32,33,255,256,6017,6143,6144,6145,8191,8192,32769,65535,65536}) {
        for (U kind = 0; kind < 8; ++kind) {
            U marked[2048];
            for (U& word : marked) {
                word = kind == 0 ? ~0u : 0u;
                for (U i = 1; i < kind; ++i) word |= U(rng());
            }
            Masks masks[256];
            U starts[256], order[256];
            std::iota(order,order+256,0);
            std::shuffle(order,order+256,rng);
            U used = 0;
            for (U lane : order) {
                starts[lane] = used;
                used += masks[lane].collect(marked,lane,length);
            }
            std::vector<U> got, expected;
            for (U base = 0; base < used; base += Masks::page) {
                unsigned short offsets[Masks::page]{};
                for (U lane : order) masks[lane].scatter(offsets,lane,starts[lane],base);
                for (U i = 0; i < std::min(used-base,Masks::page); ++i)
                    got.push_back(offsets[i]);
            }
            for (U j = 0; j < length; ++j)
                if (!(marked[j/32] & (1u<<(j%32)))) expected.push_back(j);
            std::sort(got.begin(),got.end());
            require(got == expected, "lost or repeated offset");
            ++queue_tests;
        }
    }

    U total = 0;
    for (U i = 0; i < 16; ++i) {
        const W first = edge(i), last = edge(i+1)-1;
        require(last < 4400000ULL*4400000 && last < b1*b1, "interval out of range");
        for (U j = 0; j < 4096; ++j) {
            const W k = j == 0 ? first : j == 1 ? last : first+rng()%(last-first+1);
            auto a = specialized_power(k);
            auto b = residue(target,k);
            require(a.x == b.x && a.y == b.y, "power disagreement");
            audit_power(target,{k,a.x,a.y});
            ++total;
        }
    }
    for (auto [p,m,r] : controls) {
        auto a = inverse_power28(p,m*r);
        require(a.x == 1 && a.y == 0, "positive control missed");
        audit_power(p,{m*r,1,0});
    }
    std::cout << total << " " << queue_tests << " " << edge(0) << " " << edge(16)-1 << std::endl;
    auto check_jobs = [](W first, W last) {
        auto jobs = schedule(target,first,last,true,true);
        W positions = 0, max_m = 0;
        for (auto b : jobs) {
            const W m = b.packed>>32;
            const U n = U(b.packed);
            require(n && n <= width && m*b.start >= first && b.start > b2
                    && m*(b.start + (n-1)*wheel) <= last, "off-grid block");
            positions += n;
            max_m = std::max(max_m,m);
        }
        std::cout << jobs.size() << " " << positions << " " << max_m << std::endl;
    };
    check_jobs(boundary(Big(16)<<69),boundary(Big(17)<<69)-1);
    check_jobs(edge(0),edge(1)-1);
}
