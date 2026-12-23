#pragma once
#include "grid_affine_word_residues.hpp"
#include <cassert>
#include <gmpxx.h>
#include <type_traits>
#include <vector>

// A nested evaluation of X^d+1. The twiddle for node i is psi raised
// to the bit reversal of i. Inverse twiddles use the same table.
template<unsigned Bits>
class GridTransform {
    static_assert(Bits == 57 || Bits == 61);
    using Word = unsigned long;
    using Double = grid::Double;
    using Signed = __int128_t;
    const grid::Residues mod;
    std::vector<Word> roots, work;
    Word scale, r2;

    Word reduce(Double a) const {
        const Word correction = Word(a)*mod.negative_inverse;
        return Word((a + Double(correction)*mod.p) >> 64);
    }

    Word fold(Word a) const {
        return a - (a >> Bits)*mod.p;
    }

    template<unsigned Half>
    void square_block(Word* x, unsigned node, unsigned len) const {
        const unsigned half = Half ? Half : len/2;
        const Word w = roots[node];
        for (unsigned j = 0; j < half; ++j) {
            Word a = x[j];
            if constexpr (Bits == 61) a = fold(a);
            const Word b = reduce(Double(x[j+half])*w);
            x[j] = a+b;
            x[j+half] = a+2*mod.p-b;
        }
        if constexpr (Half == 1) {
            for (unsigned i = 0; i < 2; ++i) {
                const Word a = fold(x[i]);
                x[i] = reduce(Double(a)*a);
            }
        } else if constexpr (Half == 0) {
            if (half == 8) {
                square_block<4>(x, node*2, half);
                square_block<4>(x+half, node*2+1, half);
            } else {
                square_block<0>(x, node*2, half);
                square_block<0>(x+half, node*2+1, half);
            }
        } else {
            square_block<Half/2>(x, node*2, half);
            square_block<Half/2>(x+half, node*2+1, half);
        }
        const unsigned count = unsigned(roots.size())/(2*half);
        const Word inverse = mod.p-roots[3*count-1-node];
        for (unsigned j = 0; j < half; ++j) {
            const Word a = x[j], b = x[j+half];
            x[j] = fold(a+b);
            x[j+half] = reduce(Double(a+2*mod.p-b)*inverse);
        }
    }

public:
    GridTransform(Word p, Word nonresidue, unsigned d, const mpz_class& complement)
        : mod(p), roots(d), work(d), r2(mod.scale) {
        assert(d >= 8 && d <= (1u << (Bits == 61 ? 22 : 21)) && !(d & (d-1)));
        const Word generator = mod.multiply(nonresidue, mod.scale);
        Word root = mod.power(generator, (mod.p-1)/(2*d));
        assert(mod.power(root,d) == mod.p-mod.one);
        roots[0] = mod.one;
        for (unsigned m = d/2; m; m /= 2) {
            roots[m] = root;
            root = mod.multiply(root,root);
        }
        for (unsigned m = 1; m < d; m *= 2)
            for (unsigned j = 1; j < m; ++j)
                roots[m+j] = mod.multiply(roots[m], roots[j]);
        // Input is divided by R, the pointwise Montgomery square by
        // another R, and the last reduction by R once more. Undo R^-4.
        const Word q = mpz_fdiv_ui(complement.get_mpz_t(), mod.p);
        const Word denom = Word(Double(q)*d % mod.p);
        const Word inv = mod.power(mod.multiply(denom, mod.scale), mod.p-2);
        scale = mod.multiply(inv, Word(Double(mod.scale)*mod.scale % mod.p));
    }

    template<class Digit>
    void apply(const std::vector<Digit>& input, Word multiplier) {
        for (unsigned i = 0; i < work.size(); ++i) {
            const Digit x = input[i];
            Signed a = Signed(mod.p)<<64;
            if constexpr (std::is_same_v<Digit, Signed>)
                a += Word(x) + (x >> 64)*mod.one;
            else
                a += x.lo + Signed(x.mid)*mod.one + Signed(x.high)*r2;
            work[i] = reduce(Double(a));
        }
        if (work.size() == 8) square_block<4>(work.data(), 1, 8);
        else square_block<0>(work.data(), 1, unsigned(work.size()));
        const Word factor = (scale*multiplier) % mod.p;
        for (Word& x : work) {
            const Word y = reduce(Double(x)*factor);
            x = y >= mod.p ? y-mod.p : y;
        }
    }

    Word operator[](unsigned i) const { return work[i]; }
};
