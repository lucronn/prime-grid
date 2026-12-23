// Check the new label at every address, then return only low words of surviving indices.
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>

using Word = std::uint64_t;
using Wide = __uint128_t;

struct Row {
    Word u_low, u_high, z, k_low;
};

struct Scale {
    Word a, odd_radical, d_mod_4a, d_low, mask;
};

Word inverse(Word a, Word m) {
    // m <= 2^37 and gcd(a,m)=1 by construction.
    std::int64_t x = 1, y = 0;
    const Word modulus = m;
    while (m) {
        const std::int64_t t = x - std::int64_t(a/m)*y;
        const Word r = a%m;
        a = m;
        m = r;
        x = y;
        y = t;
    }
    if (a!=1) return 0;
    return x<0 ? Word(x+std::int64_t(modulus)) : Word(x);
}

int main() {
    std::array<Row,62> rows;
    Word q, period, width;
    if (std::fread(&q,8,1,stdin)!=1 || std::fread(&period,8,1,stdin)!=1 ||
        std::fread(&width,8,1,stdin)!=1 ||
        std::fread(rows.data(),sizeof(Row),rows.size(),stdin)!=rows.size()) return 1;
    if (width!=920562 || !(q&1) || !(period&1)) return 2;
    std::vector<Word> output;
    output.reserve(9975704);
    for (Word i=0; i<width; ++i) {
        Scale item;
        if (std::fread(&item,sizeof(Scale),1,stdin)!=1) return 3;
        const auto [a,rad,d,d_low,mask]=item;
        const Word m=4*a;
        if (a<1 || a>(Word(1)<<35) || d>=m || rad*d_low!=period) return 4;
        const Word inv=inverse(d,m);
        if (Wide(inv)*d%m!=1) return 5;
        for (unsigned row=0; row<rows.size(); ++row) {
            const auto [lo,hi,z,k]=rows[row];
            const Wide u=(Wide(hi)<<64)|lo;
            const Word target=Word(u%m)+m-(k%4)*a;
            const Word t=Word(Wide(inv)*target%m);
            if ((Wide(t)*d + (k%4)*a)%m!=u%m) return 6;
            // The word wrapping is intentional. Store ((n-5)/8) mod 2^61.
            const Word step=a*k + d_low*t + 4*a*a*period*z;
            const Word n=1+2*q*step;
            if (n%8!=5) return 7;
            if (mask & (Word(1)<<row)) output.push_back(n>>3);
        }
    }
    if (output.size()!=9975704) return 8;
    return std::fwrite(output.data(),sizeof(Word),output.size(),stdout)==output.size()?0:9;
}
