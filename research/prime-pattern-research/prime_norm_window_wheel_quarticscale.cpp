// One complete 96-unit field/root channel of the quartic square.
#include "prime_norm_window_wheel_quarticchannel.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <random>
#include <string_view>

using namespace quartic;

int main(int argc, char** argv) {
    bool paired = argc == 2 && std::string_view(argv[1]) == "--pairs";
    assert(argc == 1 || paired);
    Word x2 = mul(root, root);
    Word polynomial = holdout ? add(add(x2, root), encode(239)) : add(sub(x2, root), one);
    assert(add(mul(x2, polynomial), one) == 0);
    std::mt19937_64 rng(holdout ? 20261220434ULL : 20261220432ULL);
    for (int depth : {0, 1, 2, 3, 4, 5, 6, 7, 8, 18}) {
        int n = 1 << depth;
        Plan plain(depth, false), scaled(depth, true);
        std::vector<Word> src(6*n), dst(6*n), control(6*n);
        std::vector<Pair> work(3*n);
        for (auto& a : src) a = rng()%p;
        auto run = [&](auto kernel, const Plan& plan, std::vector<Word>& out) {
            auto start = std::chrono::steady_clock::now();
            kernel(plan, src, out, work);
            return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        };
        double first = run(channel<false,false>, plain, control);
        double second = run(channel<true,true>, scaled, dst);
        assert(control == dst);
        if (n < full) {
            for (int k = 0; k < 6*n; ++k) assert(matches(plain, src, k, dst[k]));
            if (n > 1) {
                scaled.output = plain.output;
                channel<true,true>(scaled, src, dst, work);
                assert(control != dst);
            }
        } else {
            double third = run(channel<true,false>, scaled, dst);
            assert(control == dst);
            for (int k : {0, 1, n-1, n, 3*n-1, 3*n, 5*n+31, 6*n-1})
                assert(matches(plain, src, k, dst[k]));
            std::printf("full channel %d, direct probes 8, plain, scaled7, scaled10: %.6f %.6f %.6f s\n",
                        6*n, first, second, third);
            if (paired) {
                std::array<int, 3> order{0, 1, 2};
                if (holdout) std::reverse(order.begin(), order.end());
                do {
                    for (auto& a : src) a = rng()%p;
                    std::array<double, 3> seconds{};
                    for (int id : order) {
                        if (id == 0) seconds[id] = run(channel<false,false>, plain, dst);
                        if (id == 1) seconds[id] = run(channel<true,false>, scaled, dst);
                        if (id == 2) seconds[id] = run(channel<true,true>, scaled, dst);
                        if (id == order.front()) control = dst;
                        else assert(control == dst);
                    }
                    std::printf("order %d%d%d plain10 scaled10 scaled7 %.9f %.9f %.9f\n",
                                order[0], order[1], order[2], seconds[0], seconds[1], seconds[2]);
                } while (holdout ? std::prev_permutation(order.begin(), order.end())
                                 : std::next_permutation(order.begin(), order.end()));
            }
        }
    }
    std::puts("small channels 9, direct coefficients 3066, wrong scale failures 8");
}
