// Reduced unweighted prefix reader. Keep one parity bit per residue.
#include "grid_order_new_theta36_circle.cpp"

extern "C" Word binary_prefix(Word top, Word d) {
    if (!d || d > (1ULL << 26) || top >= (1ULL << 54)) return 2;
    const Word target = top % d;
    std::vector<Word> parity((d+63)/64);
    Word answer = 0;
    Word y = 1, b = 0;
    Word x = root(24*top+1);
    if (x % 2 == 0) --x;
    if (x % 3 == 0) x -= 2;
    Word delta = x % 6 == 1 ? 2 : 4;
    for (;;) {
        const Word a = (x*x-1)/24;
        while (b <= top-a) {
            const Word residue = b % d;
            parity[residue/64] ^= Word(1) << (residue % 64);
            y += 2;
            b = (y*y-1)/2;
        }
        const Word residue = a % d;
        const Word partner = target < residue ? target+d-residue : target-residue;
        answer ^= (parity[partner/64] >> (partner % 64)) & 1;
        if (x == 1) return answer;
        x -= delta;
        delta = 6-delta;
    }
}
