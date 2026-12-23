// Cartier step for the chain (1+x_i)^3=1+x_{i-1}^3 in characteristic two.
#include <algorithm>
#include <cstdint>
#include <vector>

namespace {
using Byte = std::uint8_t;

// The input coefficient array has axes of size 5, ..., 5, 3 in low-first
// order. The bit carried into i says to multiply by x_i + x_i^2 + x_i^3.
// With no carry there is no multiplier here. The next carry is one for
// odd resulting powers. Even powers acquire x_i^3 from the next factor.
void axis(Byte *a, Byte *b, int stride) {
    for (int j = 0; j < stride; ++j) {
        Byte a0 = a[j], a1 = a[j+stride], a2 = a[j+2*stride];
        Byte a3 = a[j+3*stride], a4 = a[j+4*stride];
        Byte b0 = b[j], b1 = b[j+stride], b2 = b[j+2*stride];
        Byte b3 = b[j+3*stride], b4 = b[j+4*stride];
        a[j] = 0;
        a[j+stride] = a0;
        a[j+2*stride] = a2 ^ b0 ^ b1;
        a[j+3*stride] = a4 ^ b1 ^ b2 ^ b3;
        a[j+4*stride] = b3 ^ b4;
        b[j] = a1 ^ b0;
        b[j+stride] = a3 ^ b0 ^ b1 ^ b2;
        b[j+2*stride] = b2 ^ b3 ^ b4;
        b[j+3*stride] = b4;
        b[j+4*stride] = 0;
    }
}

void end_axis(const Byte *a, const Byte *b, Byte *v, int stride, int delta) {
    for (int j = 0; j < stride; ++j) {
        Byte b0 = b[j], b1 = b[j+stride], b2 = b[j+2*stride];
        if (delta) {
            v[j] = a[j];
            v[j+stride] = a[j+2*stride] ^ b0 ^ b1;
            v[j+2*stride] = b1 ^ b2;
        } else {
            v[j] = a[j+stride] ^ b0;
            v[j+stride] = b0 ^ b1 ^ b2;
            v[j+2*stride] = b2;
        }
    }
}
}

// exp[0] is the (possibly negative) exponent of x_0. exp[1] is the
// numerator of the inverse fractional power of x_s, with denominator r.
extern "C" void descend(Byte *v, int size, int r, int *exp, int steps) {
    std::vector<Byte> a(size), b(size);
    for (int h = 0; h < steps; ++h) {
        bool odd = (exp[0] % 2) != 0;
        exp[0] = odd ? (exp[0]-1)/2 : exp[0]/2 + 1;
        int delta = exp[1] & 1;
        exp[1] = (exp[1]+delta*r)/2;
        std::copy_n(v, size, odd ? b.data() : a.data());
        std::fill_n(odd ? a.data() : b.data(), size, Byte(0));
        int stride = 1;
        while (stride < size/3) {
            for (int j = 0; j < size; j += 5*stride)
                axis(a.data()+j, b.data()+j, stride);
            stride *= 5;
        }
        end_axis(a.data(), b.data(), v, stride, delta);
    }
}
