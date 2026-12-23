// Direct evaluation on each of the packed bases. Read increasing q=10*m*k+1.
#include "quartet_pairs.h"
#include <iostream>
#include <vector>

using namespace quartet_pairs;
constexpr Word stride = 10UL << 20;
using Tuple = std::array<Index,4>;

int main() try {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::array<Word,14> values;
    for (auto& v : values) require(bool(std::cin>>v) && v<(1UL<<21), "axis");
    Index n;
    require(bool(std::cin>>n) && n>0 && n<=57, "wrong candidate count");
    std::vector<Tuple> candidates(n);
    for (auto& tuple : candidates)
        for (auto& i : tuple) require(bool(std::cin>>i) && i<values.size(), "bad index");
    require(std::cin.get()=='\n', "expected end of header");
    std::array<Index,8192> block;
    Word previous=0, total=0, sum=0;
    while (std::cin.read(reinterpret_cast<char*>(block.data()),sizeof(block)) || std::cin.gcount()) {
        require(std::cin.gcount()%sizeof(Index)==0, "partial index");
        const size_t length=std::cin.gcount()/sizeof(Index);
        for (size_t offset=0; offset<length; ++offset) {
            const Word q=stride*block[offset]+1;
            require(q>previous && q<(1UL<<54), "bad trial order");
            previous=q;
            const ScaledProduct mul(q);
            const Word unit=(Wide(1)<<64)%q;
            auto a=values;
            for (Word& v : a) v=Wide(v)*unit%q;
            for (int b=0; b<20; ++b)
                for (Word& v : a) v=mul(v,v);
            for (Index t=0; t<n; ++t) {
                const auto [i,j,k,l]=candidates[t];
                const Word x=mul(mul(a[i],a[j]),mul(a[k],a[l]));
                const Word square=mul(x,x);
                // Evaluate 1 + x*(x-1)*(x^2+1), even for composite q.
                const Word diff=x>=unit ? x-unit : x+q-unit;
                const Word add=square+unit>=q ? square+unit-q : square+unit;
                const Word product=mul(mul(x,diff),add);
                if (product==q-unit) std::cout<<"factor "<<t<<' '<<q<<'\n';
                if (total%8191==0 && t==(total/8191)%n)
                    std::cout<<"check "<<t<<' '<<q<<' '<<(mul(product,1)+1)%q<<'\n';
            }
            ++total;
            sum+=block[offset];
        }
    }
    require(std::cin.eof() && total, "incomplete input");
    std::cout<<"total "<<total<<' '<<sum<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
