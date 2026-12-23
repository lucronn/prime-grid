// Reduced control. Reuse the same field arithmetic and integer square root.
#include "grid_order_new_theta36_circle.cpp"

// For a matching x, the carry into floor((a+b)/d) depends only on b mod d.
static inline void deposit(Word* table, Word d, Word start, Word residue, Word tag) {
    if (residue <= start) {
        table[start-residue] ^= tag;
    } else {
        table[start+d-residue] ^= advance(tag);
    }
}

// The two starts lie in [0,d), so their final degrees differ by less than d.
// The larger cutoff includes precisely the requested positions on both lines.
extern "C" Word joint(Word first, Word second, Word d, Word length, Word line_tag) {
    const Word top = std::max(first, second) + (length-1)*d;
    std::vector<Word> table(d);
    Word y = 1, y_degree = 0, y_power = 1, y_exponent = 0;
    Word score = 0, previous = length-1;
    Word x = root(24*top+1);
    if (x % 2 == 0) --x;
    if (x % 3 == 0) x -= 2;
    Word delta = x % 6 == 1 ? 2 : 4;
    for (;;) {
        Word a = (x*x-1)/24;
        while (y_degree <= top-a) {
            Word exponent = y_degree/d;
            while (y_exponent < exponent) {
                y_power = advance(y_power);
                line_tag = advance(line_tag);
                ++y_exponent;
            }
            Word residue = y_degree % d;
            deposit(table.data(), d, first, residue, y_power);
            deposit(table.data(), d, second, residue, line_tag);
            y += 2;
            y_degree = (y*y-1)/2;
        }
        Word exponent = a/d;
        while (previous > exponent) {
            score = advance(score);
            --previous;
        }
        score ^= table[a%d];
        if (x == 1) return score;
        x -= delta;
        delta = 6-delta;
    }
}
