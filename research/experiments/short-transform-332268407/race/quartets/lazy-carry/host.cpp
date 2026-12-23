#include "host.h"
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cassert>
#include <memory>

using namespace quartet_lazy;
using Z=mpz_class;
const Z B("713374297265545983033344");
const Z limit=B/2+(1UL<<24)+1;
const Z C=limit*limit*N;
constexpr U fields[]={998244353,985661441,943718401,935329793,918552577,897581057};
U mod(const Z& value,U q){return mpz_fdiv_ui(value.get_mpz_t(),q);}
Z decode(Digit d){return (Z(d.high)<<53)+static_cast<long>(d.low);}

struct Reference {Z first, second, third;};
Reference decompose(Z c){
    Z q, s;
    Z raised = c + B/2;
    mpz_fdiv_qr(q.get_mpz_t(),s.get_mpz_t(),raised.get_mpz_t(),B.get_mpz_t());
    Z t=q+B/2;
    Z last,next;
    mpz_fdiv_qr(last.get_mpz_t(),next.get_mpz_t(),t.get_mpz_t(),B.get_mpz_t());
    return {s-B/2,next-B/2,last};
}
template<U a> void test() {
    constexpr U num=32768;
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(1000UL+a);
    std::unique_ptr<U[]> src(new U[6*N]), dst(new U[6*N]);
    const Z mod3=Z(fields[0])*fields[1]*fields[2];
    Z weights[3];
    for(int k=0;k<3;++k){
        Z part=mod3/fields[k], divisor=fields[k], inv;
        assert(mpz_invert(inv.get_mpz_t(),part.get_mpz_t(),divisor.get_mpz_t()));
        weights[k]=inv*part;
    }
    std::vector<Reference> references;
    std::unique_ptr<uint8_t[]> parity(new uint8_t[N]{}),next(new uint8_t[N]{});
    constexpr U inv[]={997756929,985180161,943257601,934873089,918104065,897142785};
    Z Q=1;
    for(U q: fields) Q*=q;
    unsigned above=0, moves=0;
    for(U j=0;j<num+2;++j){
        U i=(j-2)&(N-1);
        Z value=rng.get_z_range(2*C+1);
        value-=C;
        if (j<512) {
            std::vector<Z> edges={0,1,-1,B/2,B,B*B/2,B*B, B*B/2+B/2,-B/2,-B,-B*B/2,-B*B, -B*B/2-B/2, C,-C};
            value=edges[j%edges.size()]+long(j%17)-8;
            if(value>C) value=C;
            if(value< -C) value=-C;
        } else if (j%3==0) {
            Z m=rng.get_z_range(1UL<<20);
            value=m*B*B+B*B/2+B/2+long(j%23)-11;
            if (j%2) value=-value;
        }
        if(i&1) value-=mod(value,2);
        else {
            parity[i/2]=j%7<3;
            parity[i/2+N/2]=parity[i/2]^mod(value,2);
        }
        assert(abs(value)<=C);
        above+=abs(value)>Q/2;
        for(U f=0;f<6;++f) src[f*N+i]=mod(value*inv[f],fields[f]);
        const auto ref=decompose(a*value);
        const auto got=split<a>(src.get(),parity.get(),i);
        if(ref.first!=decode(got.first)||ref.second!=decode(got.second)||ref.third!=got.third){
            std::cerr<<"split "<<i<<" "<<value<<'\n'<<ref.first<<" vs "<<decode(got.first)<<'\n'
                     <<ref.second<<" vs "<<decode(got.second)<<'\n'<<ref.third<<" vs "<<got.third<<'\n';
            std::exit(1);
        }
        assert(abs(ref.first)<=B/2 && abs(ref.second)<=B/2 && abs(ref.third)<(1UL<<24));
        references.push_back(ref);
    }
    for(blockIdx.x=0;blockIdx.x*(threads-2)<num;++blockIdx.x){
        for(threadIdx.x=0;threadIdx.x<threads;++threadIdx.x){
            U j=blockIdx.x*(threads-2)+threadIdx.x;
            if (j>=num+2) break;
            carry<a>(src.get(),dst.get(),parity.get(),next.get());
            if(threadIdx.x<2) continue;
            U i=j-2;
            Z current=references[j].first + (i ? 1 : -1)*references[j-1].second;
            Z previous=references[j-1].first + (i!=1 ? 1 : -1)*references[j-2].second;
            auto recenter=[](Z value) {return int(value>=B/2)-int(value< -B/2);};
            const int adjust=recenter(current);
            moves += adjust!=0;
            Z expect=current-B*adjust + (i ? 1 : -1)*recenter(previous)
                            + (i>=2 ? 1 : -1)*references[j-2].third;
            assert(next[i]==mod(expect,2));
            Z got=(weights[0]*dst[i]+weights[1]*dst[N+i]+weights[2]*dst[2*N+i])%mod3;
            if(got>mod3/2) got-=mod3;
            assert(expect==got && abs(got)<=limit);
            for(U f=0;f<6;++f) {
                U want=mod(expect,fields[f]);
                if(want!=dst[f*N+i]) {
                    std::cerr<<i<<" @"<<fields[f]<<" residue "<<want<<" vs "<<dst[f*N+i]<<'\n';
                    std::exit(1);
                }
            }
        }
    }
    std::cout<<"PASS multiplier="<<a<<" crossings="<<above<<" corrections="<<moves<<" splits="<<references.size()<<" digits="<<num<<" residues="<<num*6<<'\n';
}
int main(){
    test<1>();
    test<3>();
}
