#include "host.h"
#include <random>
#include <iostream>
#include <cassert>

using W=uint64_t;
using Wide=__uint128_t;
constexpr W maxk=(W(1)<<38)-1;
constexpr W mink=W(1)<<9;
constexpr W boundary=W(1)<<23;
constexpr Wide radix=Wide(1)<<64;
unsigned total=0, hits=0, target=0;

void test(W k,unsigned odd,unsigned shift){
    assert(mink<=k&&k<=maxk&&shift<=63);
    const W q=(k<<23)+1;
    const W value=tf_power(k,odd,shift);
    const W minus=tf_minus_one(k);
    W power=(Wide(odd)<<shift)%q;
    const W encoded=(power*radix)%q;
    assert(encoded==quartet_tf::seed(q,odd,shift));
    for(int j=0;j<22;++j) power=Wide(power)*power%q;
    const W expected=(radix*power)%q;
    assert(value==expected);
    assert(minus==q-radix%q);
    assert((value==minus)==(power==q-1));
    hits+=value==minus;
    target+=odd==79200457&&shift==53;
    ++total;
}

int main(){
    test(3377,321392729,51);
    assert(hits==1);
    for(W k : {mink,mink+1,boundary-2,boundary-1,boundary,boundary+1,maxk-1,maxk}){
        for(unsigned odd : {0u,1u,3u,79200457u,(1u<<29)-1,1u<<29,~0u}){
            for(unsigned s=0;s<64;++s) test(k,odd,s);
        }
    }
    std::mt19937_64 rng(332268407);
    for(int bit=9;bit<38; ++bit){
        for(unsigned t=0;t<8192;++t){
            const W k=(W(1)<<bit)+(rng()% (W(1)<<bit));
            test(k,79200457,53);
            test(k,unsigned(rng()),rng()%64);
        }
    }
    for(W k=boundary-65536;k<boundary+65536;++k) test(k,79200457,53);
    std::cout<<"PASS total="<<total<<" target="<<target<<" matches="<<hits<<"\n";
}
