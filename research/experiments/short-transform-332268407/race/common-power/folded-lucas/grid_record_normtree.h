#pragma once

#include <cstdint>

constexpr unsigned limit = 536838145;
constexpr unsigned low = 16777215;

// L and R are the norms at the endpoints. The cross term c satisfies c²-LR=2.
// Recurse on the larger child label and loop on the smaller, bounding stack depth.
template<class Visitor>
static void tree(const uint8_t *pixels, Visitor &visit, unsigned left, unsigned right, unsigned c) {
    while (true) {
        unsigned w = left + c;
        unsigned other = right + c;
        unsigned p = w + other;
        if (p > limit) return;
        if ((p & 1) && p > low && (pixels[p >> 5] & (1 << ((p >> 2) & 7)))) {
            visit(p, w, left);
        }
        if (left < right) {
            if (p + right + 2*other <= limit) tree(pixels, visit, p, right, other);
            right = p;
            c = w;
        } else {
            if (p + left + 2*w <= limit) tree(pixels, visit, left, p, w);
            left = p;
            c = other;
        }
    }
}
