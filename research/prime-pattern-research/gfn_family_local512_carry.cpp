// Consume the exact generated carry on five consecutive physical coefficients.
#include <array>
#include <cassert>
#include <iostream>
#include <gfn_discovery_direct_carry.cuh>

using Plane = std::array<direct::U,11>;

template<int A>
void check(int draw, int slope) {
    constexpr auto plan = direct::parameters<A>();
    static_assert(plan.scaled);
    direct::First prior{};
    int incoming = 0;
    bool changed = false;
    for (int i=0; i<5; ++i) {
        Plane data{}, output{};
        for (auto& word : data) std::cin >> word;
        const auto x = direct::resident_recover<A>(data.data(),1,0);
        for (int k=0; k<6; ++k) assert(x.p[k]==0);
        auto y = direct::project<A>(x,prior.sent,draw);
        const auto bit = direct::emit<A>(y,incoming,output.data(),1);
        int expected, tag;
        std::cin >> expected >> tag;
        assert(y.h==expected && bit==tag);
        if (i==2) assert(y.h==slope);
        if (i>=3) {
            assert(data==Plane{});
            // Drop the complete incoming edge at the start of the zero strip.
            direct::S zero[6]{};
            Plane damaged{};
            auto empty = direct::project<A>(x,zero,draw);
            assert(empty.h==0 && direct::emit<A>(empty,0,damaged.data(),1)==0);
            assert(damaged==Plane{});
            for (int f=0; f<11; ++f) changed |= direct::S(output[f])%plan.q[f]!=0;
            if (i==3) assert(bit==(slope&1));
            if (i==4) assert(y.h==0);
        }
        for (int f=0; f<11; ++f) {
            int residue;
            std::cin >> residue;
            assert(std::cin && direct::S(output[f])==residue);
        }
        prior = x;
        incoming = y.h;
    }
    int nonzero;
    std::cin >> nonzero;
    assert(std::cin && nonzero==changed);
}

int main() {
    int count;
    std::cin >> count;
    assert(std::cin && count>0);
    for (int i=0; i<count; ++i) {
        int a, draw, slope;
        std::cin >> a >> draw >> slope;
        assert(a==1 || a==3);
        if (a==1) check<1>(draw,slope);
        else check<3>(draw,slope);
    }
    std::cout << "Compiled five-position records " << count << '\n';
}
