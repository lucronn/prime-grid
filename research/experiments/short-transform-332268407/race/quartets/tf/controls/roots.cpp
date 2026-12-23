// Generate positive controls. Python separately proves the retained q prime.
#include <cstdint>
#include <iostream>
using U = uint64_t;
using W = unsigned __int128;
constexpr U L = 1UL << 22;

U power(U a, U e, U q) {
    U result = 1;
    for (; e; e >>= 1) {
        if (e & 1) result = W(result)*a % q;
        a = W(a)*a % q;
    }
    return result;
}

bool search(U k) {
    U q = (k << 23) + 1;
    if (power(2, q-1, q) != 1) return false;
    U g = 3;
    while (g < 64 && power(g, (q-1)/2, q) != q-1) g += 2;
    if (g >= 64) return false;
    U w = power(g, k, q);
    U d = W(w) * power((q+1)/2, 53, q) % q;
    U step = (W(power(w, 2, q)) << 64) % q;
    // q-1 is divisible by 2^23, so -1/q = -1+u-u^2 mod 2^64.
    U u = q-1, inverse = u-u*u-1;
    for (U i = 0; i < L/2; ++i) {
        // The opposite root is q-d. Exactly one sign is odd.
        U odd = (d & 1) ? d : q-d;
        if (odd < (1UL << 32) && odd >= 79200457 && odd % 3) {
            U j = 2*i+1 + ((d & 1) ? 0 : L);
            std::cout << k << ' ' << q << ' ' << odd << ' ' << g << ' ' << j << '\n';
            return true;
        }
        // d stays unscaled, step alone carries the factor 2^64.
        W t = W(d)*step;
        d = (t+W(U(t)*inverse)*q) >> 64;
        if (d >= q) d -= q;
    }
    return false;
}

int main() {
    U first;
    int step, count;
    while (std::cin >> first >> step >> count) {
        for (unsigned i=0; i<16384 && count; ++i) {
            U k = first + U(step)*i;
            if (search(k)) --count;
        }
        if (count) return 1;
    }
}
