// Enumerate all signed six-bit products, including biases, independently
// of the full-word classification. A final additive bias is freely chosen.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

constexpr int R = 64;
constexpr int q = 17;
constexpr int half = q/2;
constexpr int width = 3*q/2;
using Table = std::array<int, q>;

int low(int x) {
    return ((x+R/2)&(R-1))-R/2;
}

int high(int x) {
    return (x-low(x-R/2)-R/2)/R;
}

struct Results {
    uint64_t total = 0;
    uint64_t accepted = 0;
    unsigned mask = 0;

    template<class Expression>
    void check(Expression raw) {
        // Width < R/2 makes each difference from the first value unique.
        // All such differences must fit a single translate of the interval.
        ++total;
        const int first = raw(0);
        const int slope = low(raw(1)-first);
        int lower = std::min(slope,0), upper = std::max(slope,0);
        if (upper-lower > width) return;
        for (int i=2; i<q; ++i) {
            const int delta = low(raw(i)-first);
            if ((delta-i*slope)%q) return;
            lower = std::min(lower,delta);
            upper = std::max(upper,delta);
            if (upper-lower > width) return;
        }
        mask |= 1u << ((slope+2*q)%q);
        ++accepted;
    }

    void report(const char* label) const {
        std::cout << label << " " << total << " " << accepted << " weights";
        for (int i=0; i<q; ++i) if ((mask>>i)&1) std::cout << " " << i;
        std::cout << "\n";
    }
};

int main() {
    for (int i=-4096; i<=4096; ++i) {
        assert(high(i)*R<=i && i<(high(i)+1)*R);
        assert(low(i)>=-R/2 && low(i)<R/2 && (low(i)-i)%R==0);
    }
    Results high_low, parallel, low_high;
    for (int t=-R/2; t<R/2; ++t) {
        for (int b=0; b<R; ++b) {
            Table high_part, low_part;
            for (int i=0; i<q; ++i) {
                const int value = t*(i-half)+b;
                high_part[i] = high(value);
                low_part[i] = low(value);
            }
            for (int a=-R/2; a<R/2; ++a) {
                for (int sign : {-1,1}) {
                    parallel.check([&](int i){ return a*(i-half)+sign*high_part[i]; });
                }
                for (int u=-1; u<=1; ++u) {
                    for (int v=-1; v<=1; ++v) {
                        high_low.check([&](int i){
                            return a*(high_part[i]+v*(i-half))+u*(i-half);
                        });
                        for (int c=0; c<R; ++c) {
                            low_high.check([&](int i){
                                return high(a*low_part[i]+v*(i-half)+c)+u*(i-half);
                            });
                        }
                    }
                }
            }
        }
    }
    high_low.report("high-low");
    parallel.report("parallel");
    low_high.report("low-high");
    constexpr unsigned trivial = 3u | (1u << (q-1));
    assert(high_low.mask==trivial && parallel.mask==trivial);
    assert(low_high.mask==(1u<<q)-1);

    // The short input interval in this toy field does not visit both
    // extrema of the low word near each end. Weight 2 is an exception.
    int smallest = R, largest = -R;
    for (int y=-half; y<=half; ++y) {
        const int out = high(-17*low(-4*y+12)-y+36)+y;
        assert((out-2*y+3)%q==0);
        smallest = std::min(smallest,out);
        largest = std::max(largest,out);
    }
    assert(largest-smallest==24);
}
