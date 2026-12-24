// Normalized real digits. X^m = i packs each opposite pair without a twist pass.
#include <cassert>
#include <cmath>
#include <vector>

template<class T>
struct Pair {
    T real, imag;
};

template<class T>
Pair<T> times(Pair<T> a, Pair<T> b) {
    return {std::fma(a.real, b.real, -(a.imag*b.imag)),
            std::fma(a.real, b.imag, a.imag*b.real)};
}

// Children fix successive low bits of the root index. Their memory order
// is bit reversed, and the inverse consumes exactly that order.
int next_root(int index, int count) {
    int bit = count/2;
    while (bit && (index & bit)) {
        index ^= bit;
        bit >>= 1;
    }
    return index ^ bit;
}

template<class T, bool inverse>
void stage(std::vector<Pair<T>>& x, int count, const double* table) {
    const int half = int(x.size())/(2*count);
    int index = 0;
    for (int block = 0; block < count; ++block) {
        const int pos = 2*(count-1+index);
        const Pair<T> w{T(table[pos]), T(table[pos+1])};
        const int start = block*2*half;
        for (int j = start; j < start+half; ++j) {
            const auto a = x[j], b = x[j+half];
            if constexpr (inverse) {
                x[j] = {a.real+b.real, a.imag+b.imag};
                x[j+half] = times<T>({a.real-b.real, a.imag-b.imag}, {w.real, -w.imag});
            } else {
                const auto y = times(b, w);
                x[j] = {a.real+y.real, a.imag+y.imag};
                x[j+half] = {a.real-y.real, a.imag-y.imag};
            }
        }
        index = next_root(index, count);
    }
    assert(index == 0);
}

template<class T>
void square(int m, const double* input, const double* table, double* output) {
    std::vector<Pair<T>> x(m);
    for (int j = 0; j < m; ++j)
        x[j] = {T(input[j]), T(input[m+j])};
    for (int count = 1; count < m; count *= 2)
        stage<T, false>(x, count, table);
    for (auto& y : x)
        y = times(y, y);
    for (int count = m/2; count; count /= 2)
        stage<T, true>(x, count, table);
    const T scale = T(1)/T(m);
    for (int j = 0; j < m; ++j) {
        output[j] = double(x[j].real*scale);
        output[m+j] = double(x[j].imag*scale);
    }
}

extern "C" void estimate(int m, const double* input, const double* table,
                          double* output, bool single) {
    assert(m >= 2 && m <= (1 << 20) && !(m & (m-1)));
    if (single)
        square<float>(m, input, table, output);
    else
        square<double>(m, input, table, output);
}

extern "C" double fused(double x, double y, double z) {
    return std::fma(x, y, z);
}
