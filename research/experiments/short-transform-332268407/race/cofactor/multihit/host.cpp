// Exercise the same planStage2 -> planWindow interface used by the GPU worker.
#include "Pm1.h"
#include <iostream>

int main() {
    u64 low,high,span;
    u32 d,m;
    while (std::cin >> low >> high >> d >> m >> span) {
        const auto plan = pm1::planStage2(low,high,d,m,span);
        std::cout << plan.nPrimes << ' ' << plan.nPairs << ' ' << plan.nNeeded << ' '
                  << plan.nTable() << ' ' << plan.nWindows() << ' ' << plan.nCross << '\n';
        pm1::Stage2Window window;
        for (u64 w=0; w<plan.nWindows(); ++w) {
            pm1::planWindow(plan,w,window);
            if (window.idx.size()!=plan.windowNeeded[w]) return 2;
            for (u64 k=window.kLo; k<window.kHi; ++k) {
                for (u32 i=0; i<window.count(k); ++i)
                    std::cout << k << ' ' << plan.ns.at(window.items(k)[i]) << '\n';
            }
        }
    }
    return std::cin.eof() ? 0 : 1;
}
