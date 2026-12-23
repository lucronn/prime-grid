// Odd segmented Eratosthenes for both independent rank checks.
#pragma once
#include <algorithm>
#include <cassert>
#include <vector>

#ifdef NDEBUG
#error "Run this verifier with assertions enabled"
#endif

constexpr int limit = 536838145;
constexpr int step = 30030;

template <class Visitor>
void visit_in_order(Visitor visit) {
    std::vector<int> divisors;
    for (int p = 3; p * p <= limit; p += 2) {
        bool prime = true;
        for (int q : divisors) {
            if (q * q > p) break;
            if (p % q == 0) {
                prime = false;
                break;
            }
        }
        if (prime) divisors.push_back(p);
    }
    visit(2);
    constexpr int size = 65536;
    std::vector<unsigned char> composite(size);
    for (int low = 3; low <= limit; low += 2 * size) {
        int high = std::min(limit, low + 2 * (size - 1));
        std::fill(composite.begin(), composite.end(), 0);
        for (int p : divisors) {
            if (p * p > high) break;
            int start = std::max(p * p, ((low + p - 1) / p) * p);
            if (start % 2 == 0) start += p;
            for (int n = start; n <= high; n += 2 * p) composite[(n - low) / 2] = 1;
        }
        for (int n = low; n <= high; n += 2)
            if (!composite[(n - low) / 2]) visit(n);
    }
}
