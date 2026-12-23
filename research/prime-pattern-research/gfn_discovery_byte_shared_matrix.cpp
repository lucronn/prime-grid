// Recover the outer three levels from the generated staged column routines.
#include <array>
#include <cassert>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include <gfn_skipped_pair_transform.cuh>

#ifdef NDEBUG
#error Enable matrix consistency checks.
#endif

namespace {
using folded_transform::Bank;
using folded_transform::S;
using namespace folded_transform::detail;
using Lanes = std::array<ColumnWords, 2>;
using Matrix = std::array<std::array<S, 8>, 8>;

constexpr S ColumnWords::*word[] = {
    &ColumnWords::r0, &ColumnWords::r1, &ColumnWords::r2, &ColumnWords::r3,
    &ColumnWords::r4, &ColumnWords::r5, &ColumnWords::r6, &ColumnWords::r7,
    &ColumnWords::r8, &ColumnWords::r9, &ColumnWords::r10, &ColumnWords::r11,
    &ColumnWords::r12, &ColumnWords::r13, &ColumnWords::r14, &ColumnWords::r15
};

S residue(S x, S q) {
    const S r = x % q;
    return r < 0 ? r + q : r;
}

// The outer side pairs each even or odd word with its partner eight
// slots away. On the inner side each group spans both physical lanes.
S& at(Lanes& x, bool inner, int group, int i) {
    if (inner) return x[i/4].*word[group + 4*(i%4)];
    return x[group%2].*word[group/2 + 2*(i/2) + 8*(i%2)];
}

template<bool Inverse>
Matrix recover(const Bank* bank, S q) {
    Matrix matrix{};
    for (int group = 0; group < 4; ++group) {
        for (int col = 0; col < 8; ++col) {
            Lanes input{}, sent{}, result{};
            at(input, Inverse, group, col) = 1;
            for (int u = 0; u < 2; ++u) {
                const int first = 2 + column_lane(16*u)/256;
                if constexpr (Inverse) {
                    // The deployed inverse fuses the first of these joins
                    // with its children. Check the split on every basis input.
                    const auto fused = layer21<2>(input[u], q, bank, first);
                    const auto children = layer2<true, 2>(input[u], q, bank, first);
                    const auto split = layer1<true, 2>(children, q, bank, first);
                    for (auto slot : word)
                        assert(fused.*slot == split.*slot);
                    const auto y = layer1<true, 2>(input[u], q, bank, first);
                    sent[u] = layer0<true, 2>(y, q, bank, first);
                } else {
                    sent[u] = layer0<false, 1>(input[u], q, bank, 1);
                }
            }
            for (int u = 0; u < 2; ++u) {
                const auto x = exchange<Inverse>(sent[u], 16*u, sent[1-u]);
                if constexpr (Inverse) {
                    result[u] = layer0<true, 1>(x, q, bank, 1);
                } else {
                    const int first = 2 + column_lane(16*u)/256;
                    const auto y = layer0<false, 2>(x, q, bank, first);
                    result[u] = layer1<false, 2>(y, q, bank, first);
                }
            }
            for (int g = 0; g < 4; ++g) {
                for (int row = 0; row < 8; ++row) {
                    const S value = residue(at(result, !Inverse, g, row), q);
                    if (g != group) assert(value == 0);
                    else if (group == 0) matrix[row][col] = value;
                    else assert(value == matrix[row][col]);
                }
            }
        }
    }
    return matrix;
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    auto bank = std::make_unique<Bank>();
    for (int i = 1; i < argc; ++i) {
        const S q = std::stoi(argv[i]);
        folded_transform::detail::make_roots(bank.get(), q);
        std::cout << q;
        for (const auto& matrix : {recover<false>(bank.get(), q), recover<true>(bank.get(), q)})
            for (const auto& row : matrix)
                for (S value : row) std::cout << ' ' << value;
        std::cout << '\n';
    }
}
