#include "host.h"
#include <gmpxx.h>

namespace {
constexpr u32 B=917504, D=B/2+25, slab=L*sizeof(u32);
constexpr u32 primes[2]={2113929217,2013265921};
constexpr u32 roots[2]={1971140334,1967256669};
constexpr u32 oddBits=47099600;
constexpr u32 steps=oddBits-1+17*L-1;

u32 power(u64 x,u32 n,u32 q) {
    u64 a=1;
    for (;n;n>>=1) {
        if (n&1) a=a*x%q;
        x=x*x%q;
    }
    return u32(a);
}

struct Tables {
    u32 root[256],twist[256],lo[4096],hi[8192];
    Tables(u32 q,u32 psi,bool inverse) {
        for (u64 k=3;k*k<=q;k+=2) check(q%k!=0,"field composite");
        check(q%(2*L)==1 && power(psi,L,q)==q-1,"wrong primitive root");
        if (inverse) psi=power(psi,q-2,q);
        auto fill=[&](u32 *dst,u32 n,u32 stride,u64 scale) {
            u32 ratio=power(psi,stride,q);
            u64 v=scale%q;
            for (u32 i=0;i<n;++i) {
                dst[i]=u32(v);
                v=v*ratio%q;
            }
        };
        fill(root,256,2*L/256,R);
        fill(twist,256,L/256,inverse ? power(L,q-2,q) : (R%q)*(R%q)%q);
        fill(lo,4096,1,R);
        fill(hi,8192,4096,R);
    }
};

struct Transform {
    Host& host;
    Kernel pass[2][5],reconstruct,finish;
    Buffer digits,next,tmp,work,residues,scratch,flags,tables[2][2];
    explicit Transform(Host& h):host(h) {
        for (u32 j=0;j<2;++j) {
            for (u32 inverse=0;inverse<2;++inverse) {
                Tables t(primes[j],roots[j],inverse);
                tables[j][inverse]=h.allocate(sizeof(t));
                std::memcpy(tables[j][inverse].contents,&t,sizeof(t));
            }
            for (u32 i=0;i<5;++i)
                pass[j][i]=h.compile(i==2 ? @"innerSquare" : @"columns",primes[j],i);
        }
        reconstruct=h.compile(@"crtCarry");
        finish=h.compile(@"finish");
        digits=h.allocate(slab);
        next=h.allocate(slab);
        tmp=h.allocate(slab);
        work=h.allocate(slab);
        residues=h.allocate(2*slab);
        scratch=h.allocate((L/32)*16);
        flags=h.allocate(sizeof(u32));
        std::memset(flags.contents,0,sizeof(u32));
    }

    int32_t* data() { return static_cast<int32_t*>(digits.contents); }
    void seed() {
        std::memset(digits.contents,0,slab);
        data()[0]=3;
    }

    void carry(Encoder e,u32 m) {
        [e setBuffer:residues offset:0 atIndex:0];
        [e setBuffer:digits offset:0 atIndex:1];
        [e setBuffer:next offset:0 atIndex:2];
        [e setBuffer:scratch offset:0 atIndex:3];
        [e setBuffer:flags offset:0 atIndex:4];
        [e setBytes:&m length:sizeof(m) atIndex:5];
        dispatch(e,reconstruct,L,256);
        dispatch(e,finish,L/32,256);
    }

    void square(Encoder e,u32 m) {
        for (u32 j=0;j<2;++j) {
            Buffer forward=tables[j][0],backward=tables[j][1];
            for (u32 i=0;i<5;++i) {
                if (i==2) {
                    [e setBuffer:work offset:0 atIndex:0];
                    [e setBuffer:forward offset:0 atIndex:1];
                    [e setBuffer:backward offset:0 atIndex:2];
                } else {
                    Buffer input=i==0 ? digits : i==3 ? work : tmp;
                    Buffer output=i==1 ? work : i==4 ? residues : tmp;
                    [e setBuffer:input offset:0 atIndex:0];
                    [e setBuffer:output offset:(i==4 ? j*slab : 0) atIndex:1];
                    [e setBuffer:tables[j][i>=3] offset:0 atIndex:2];
                }
                dispatch(e,pass[j][i],L/8,256);
            }
        }
        carry(e,m);
        Buffer prior=digits;
        digits=next;
        next=prior;
    }

    void run(const std::vector<u32>& multipliers) {
        host.run([&](Encoder e) {
            for (u32 m:multipliers) square(e,m);
        });
        u32 status=*static_cast<u32*>(flags.contents);
        if (status) std::printf("FLAGS %u\n",status);
        check(status==0,"range or parity failure");
    }
};

void stress(Transform& test) {
    // For a constant input digit D, the raw signed convolution is
    // C_i=(2i+2-L)D^2. Check both complete planes and show that the
    // difference of raw coefficients and output is zero mod B^L+1.
    constexpr int64_t d2=int64_t(D)*D;
    for (u32 m:{1,3}) {
        std::fill_n(test.data(),L,int32_t(D));
        test.run({m});
        auto r=static_cast<const u32*>(test.residues.contents);
        auto x=test.data();
        for (u32 j=0;j<2;++j) {
            const u32 p=primes[j];
            u32 value=p-u32((L-2)*d2%p);
            const u32 delta=u32(2*d2%p);
            for (u32 i=0;i<L;++i) {
                check(r[j*L+i]==value,"wrong raw convolution");
                value+=delta;
                if (value>=p) value-=p;
            }
        }
        auto diff=[&](u32 i)->Wide { return Wide(2*int(i)+2-int(L))*d2*m-x[i]; };
        // A quotient c with sum(diff_i*B^i)=c*(B^L+1) must equal the
        // top carry or that carry plus one. Here the top term is positive.
        Wide quotient=0;
        for (u32 i=L-4;i<L;++i) quotient=(quotient+diff(i))/B;
        bool matched=false;
        for (Wide c=quotient-1;c<=quotient+1;++c) {
            Wide carry=-c;
            bool exact=true;
            for (u32 i=0;i<L;++i) {
                Wide v=carry+diff(i);
                if (v%B!=0) { exact=false; break; }
                carry=v/B;
            }
            if (exact && carry==c) matched=true;
        }
        check(matched,"incorrect carry");
        std::printf("PASS dense %u %u\n",m,L);
    }
    // Odd diagonal parity paired with two zero residues implies |C|=P.
    test.seed();
    std::memset(test.residues.contents,0,2*slab);
    test.host.run([&](Encoder e){ test.carry(e,1); });
    check(*static_cast<u32*>(test.flags.contents)&1,"missed CRT corruption");
    std::puts("PASS parity injection");
}

struct Exponent {
    mpz_class odd;
    Exponent() {
        mpz_ui_pow_ui(odd.get_mpz_t(),7,L);
        check(mpz_sizeinbase(odd.get_mpz_t(),2)==oddBits,"wrong odd exponent length");
    }
    u32 bit(u32 step) const {
        return step<oddBits && mpz_tstbit(odd.get_mpz_t(),oddBits-step-1);
    }
    u32 prefix(u32 n) const {
        u32 x=1;
        for (u32 i=1;i<=n;++i) x=2*x+bit(i);
        return x;
    }
    std::vector<u32> group(u32 offset,u32 n) const {
        std::vector<u32> m;
        for (u32 i=1;i<=n;++i) m.push_back(bit(offset+i) ? 3 : 1);
        return m;
    }
};

// Balanced divide-and-conquer conversion. B^n = 7^n << (17n), so
// only the short odd part participates in each multiplication.
mpz_class combine(const int32_t *digits,u32 level,const std::array<mpz_class,25>& seven) {
    if (level==5) {
        mpz_class value=0;
        for (int i=31;i>=0;--i) {
            value*=B;
            value+=digits[i];
        }
        return value;
    }
    u32 half=1u<<(level-1);
    auto high=combine(digits+half,level-1,seven);
    high*=seven[level-1];
    high<<=17*half;
    high+=combine(digits,level-1,seven);
    return high;
}

void hash(const char* label,const void *data,size_t n) {
    unsigned char result[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(data,CC_LONG(n),result);
    std::printf("%s ",label);
    for (auto byte:result) std::printf("%02x",byte);
    std::puts("");
}

void prefix(Transform& test,const Exponent& exp) {
    test.seed();
    for (u32 i=0;i<24;i+=8) test.run(exp.group(i,8));
    test.run(exp.group(24,3));
}

void oracle(Transform& test,const Exponent& exp) {
    prefix(test,exp);
    const u32 e=exp.prefix(27);
    check(e==253256417,"incorrect exponent prefix");
    std::array<mpz_class,25> seven;
    seven[0]=7;
    for (u32 i=1;i<=24;++i) seven[i]=seven[i-1]*seven[i-1];
    check(seven[24]==exp.odd,"power disagreement");
    mpz_class n=(exp.odd<<(17*L))+1;
    auto actual=combine(test.data(),24,seven);
    if (actual<0) actual+=n;
    check(actual>0 && actual<n,"unnormalized output");
    mpz_class x;
    mpz_ui_pow_ui(x.get_mpz_t(),3,e);
    check(x>n,"first reduction absent");
    // Subtract floor(x/(N-1))*N without dividing 401M bits by N.
    mpz_class upper=x>>(17*L),q,rem;
    mpz_tdiv_qr(q.get_mpz_t(),rem.get_mpz_t(),upper.get_mpz_t(),exp.odd.get_mpz_t());
    mpz_fdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),17*L);
    x+=(rem<<(17*L));
    x-=q;
    if (x<0) x+=n;
    check(x==actual,"base-3 GMP mismatch");
    std::printf("PASS GMP 27 %u %zu\n",e,mpz_sizeinbase(actual.get_mpz_t(),2));
    hash("DIGITS27",test.data(),slab);
}

void benchmark(Transform& test,const Exponent& exp,bool reverse) {
    prefix(test,exp);
    hash("DIGITS27",test.data(),slab);
    std::vector<int32_t> saved(test.data(),test.data()+L);
    for (bool pure:{reverse,!reverse}) {
        std::copy(saved.begin(),saved.end(),test.data());
        u32 offset=pure ? oddBits-1 : 27;
        u32 triples=0;
        auto start=Clock::now();
        for (u32 i=0;i<64;i+=8) {
            auto multipliers=exp.group(offset+i,8);
            triples+=std::count(multipliers.begin(),multipliers.end(),3u);
            test.run(multipliers);
        }
        double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count()/64;
        std::printf("BENCH %s %u %.8f\n",pure?"pure":"prefix",triples,ms);
        hash(pure?"PURE64":"DIGITS91",test.data(),slab);
    }
}
} // namespace

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    @autoreleasepool {
        try {
            check(argc==2,"expected one mode");
            std::string mode=argv[1];
            Host host;
            Transform test(host);
            if (mode=="stress") stress(test);
            else if (mode=="oracle") oracle(test,Exponent());
            else if (mode=="forward" || mode=="reverse") benchmark(test,Exponent(),mode=="reverse");
            else throw std::runtime_error("unknown mode");
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
