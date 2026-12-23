// Rotate packed parity tables at a cut of the signed sphere tree.
#include "grid_sphere_tree.cpp"
#include <cassert>

namespace {
using Word = std::uint64_t;

struct Normal {
    int x, y, z;
};

void append_normals(Normal p, int depth, std::vector<Normal>& out) {
    if (!depth) {
        out.push_back(p);
        return;
    }
    const int first = 3*p.y + p.z;
    for (int s : {1, -1})
        append_normals({s*first, p.z-p.y, 2*p.x}, depth-1, out);
}

// The position at j is read from position j-shift of the source.
void rotate(const Word* input, Word* dest, unsigned words, unsigned shift) {
    const unsigned offset = shift / 64;
    const unsigned bits = shift % 64;
    const unsigned begin = words-offset;
    if (bits == 0) {
        std::copy_n(input+begin, offset, dest);
        std::copy_n(input, begin, dest+offset);
        return;
    }
    for (unsigned j = 0; j < words; ++j) {
        const unsigned next = (begin+j) & (words-1);
        const unsigned prev = (next-1) & (words-1);
        dest[j] = (input[next] << bits) | (input[prev] >> (64-bits));
    }
}
} // namespace

extern "C" void direct_histogram(int h, std::uint8_t* result) {
    const unsigned width = 4u << h;
    std::fill_n(result, width, 0);
    walk({1,1,1}, 2*h, [&](Point p) {
        result[(unsigned(p.z) >> 2) & (width-1)] ^= 1;
    });
}

extern "C" void packed_histogram(int h, std::uint8_t* result) {
    assert(5 <= h && h <= 13);
    const unsigned n = 1u << h;
    const unsigned width = 4*n;
    const unsigned words = width/64;
    const unsigned half = words/2;
    std::vector<Point> left;
    std::vector<Normal> right;
    walk({1,1,1}, h, [&](Point p) { left.push_back(p); });
    append_normals({0,0,1}, h, right);
    std::vector<unsigned> phase(width);
    unsigned value = 1;
    for (unsigned i = 0; i < width; ++i) {
        phase[value >> 2] = i;
        value = (5*value) & (4*width-1);
    }
    auto at = [&](unsigned i, unsigned j) {
        const Point p = left[i];
        const Normal l = right[j];
        const unsigned z = 2*p.u*l.x + 3*p.y*l.y + p.z*l.z;
        return phase[(z >> 2) & (width-1)];
    };
    std::vector<Word> table(n*words), next(n*words), rotated(words);
    for (unsigned j = 0; j < n; ++j) table[j*words] = 1;
    for (unsigned step = n/2; step; step /= 2) {
        for (unsigned i = 0; i < n/(2*step); ++i) {
            for (unsigned j = 0; j < step; ++j) {
                const Word* a = table.data() + (2*i*step+j)*words;
                const Word* b = a + step*words;
                const unsigned shift = (at(i,j+step)-at(i,j)) & (width-1);
                rotate(b, rotated.data(), words, shift);
                Word* lo = next.data() + (i*step+j)*words;
                Word* hi = lo + (n/2)*words;
                for (unsigned w = 0; w < half; ++w) {
                    lo[w] = a[w] ^ rotated[w];
                    lo[w+half] = a[w+half] ^ rotated[w+half];
                    hi[w] = a[w] ^ rotated[w+half];
                    hi[w+half] = a[w+half] ^ rotated[w];
                }
            }
        }
        table.swap(next);
    }
    std::vector<Word> total(words);
    for (unsigned i = 0; i < n; ++i) {
        rotate(table.data()+i*words, rotated.data(), words, at(i,0));
        for (unsigned w = 0; w < words; ++w) total[w] ^= rotated[w];
    }
    for (unsigned j = 0; j < width; ++j)
        result[j] = (total[phase[j]/64] >> (phase[j]%64)) & 1;
}
