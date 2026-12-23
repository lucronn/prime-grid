#include "sieve.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

std::vector<U> hits;
void mark(U*,U idx,U q) {
    if (idx>=total) throw std::logic_error("bad index");
    U n = first+idx/width;
    int u = int(2*(idx%width)+1)-int(width);
    W x = u<0 ? q-(-u)%q : u%q, power=2;
    while (n) {
        if (n&1) x = x*power%q;
        power = power*power%q;
        n >>= 1;
    }
    if (x+1!=q) throw std::logic_error("false positive");
    hits.push_back(idx);
}
int main() {
    std::mt19937 rng(50261);
    W matches=0, tested=0;
    for (U h=1; h<=17; ++h) {
        U edge=width<<h;
        for (int i=0; i<20; ++i) {
            U q = (i==0 ? edge+1 : i==1 ? 2*edge-1 : edge+(rng()%edge)) | 1;
            hits.clear();
            single(q,nullptr);
            std::sort(hits.begin(),hits.end());
            auto reference=hits;
            matches+=hits.size();
            tested+=rows;
            hits.clear();
            words(q,h,nullptr);
            if (hits!=reference) throw std::logic_error("parity-word mismatch");
            hits.clear();
            blocks(q,h,nullptr);
            std::sort(hits.begin(),hits.end());
            if (hits!=reference) throw std::logic_error("block mismatch");
        }
    }
    for (U q : {3,5,113,4093,8191,8193,16381}) {
        for (U row : {0u,1u,31u,32u,rows-1}) {
            hits.clear();
            small(q,row,false,nullptr);
            auto reference=hits;
            hits.clear();
            small(q,row,true,nullptr);
            std::sort(hits.begin(),hits.end());
            if (hits!=reference) throw std::logic_error("progression mismatch");
            matches+=hits.size();
            tested+=width;
        }
    }
    std::cout << "checked " << tested << " positions and " << matches << " hits\n";
}
