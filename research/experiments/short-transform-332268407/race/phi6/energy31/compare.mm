#define main prefix_main
#include "measure.mm"
#undef main
#include "exact.h"

namespace {
void fill(Square& square,int64_t value) {
    std::fill_n(static_cast<int64_t*>(square.digits.contents),2*L,value);
}

void fingerprint(Square& square,u32 step) {
    auto value=square.get();
    check(value>0 && value<values::modulus(),"invalid output");
    size_t bytes=(mpz_sizeinbase(value.get_mpz_t(),2)+7)/8,count=0;
    std::vector<unsigned char> data(bytes);
    mpz_export(data.data(),&count,1,1,1,0,value.get_mpz_t());
    check(bytes==count,"bad length");
    unsigned char hash[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(data.data(),CC_LONG(bytes),hash);
    std::printf("STATE %u ",step);
    for (auto x:hash) std::printf("%02x",x);
    std::puts("");
}

#if ENERGY
void negativeControls(Square& square) {
    // Zero residues with odd parity imply the excluded ±P.
    square.seed();
    std::memset(square.residues.contents,0,square.residues.length);
    square.host.run([&](Encoder enc){
        [enc setBuffer:square.residues offset:0 atIndex:0];
        [enc setBuffer:square.first offset:0 atIndex:1];
        [enc setBuffer:square.carry offset:0 atIndex:2];
        [enc setBuffer:square.flags offset:0 atIndex:3];
        [enc setBuffer:square.digits offset:0 atIndex:4];
        dispatch(enc,square.split,L,256);
    });
    check(*static_cast<u32*>(square.flags.contents)==1,"missed parity fault");
    std::puts("PASS parity fault");
    std::memset(square.flags.contents,0,square.flags.length);
    fill(square,(1L<<35)+(1L<<24));
    bool refused=false;
    try {
        square.run(0,1);
    } catch (const std::runtime_error& e) {
        refused=std::string(e.what())=="coefficient or carry outside proven range";
    }
    check(refused && *static_cast<u32*>(square.totals.contents)==451u*L,"missed energy fault");
    std::puts("PASS energy fault");
}

void controls() {
    Host host;
    for (auto field:fields) fieldTest(host,field);
    Square square(host);
    // Both signs exceed half the CRT product at this input. The bound
    // still proves an unambiguous lift using an extra bit of parity.
    constexpr int64_t t=1L<<34;
    fill(square,t);
    square.run(0,1);
    check(*static_cast<u32*>(square.totals.contents)==96u*L,"dense energy mismatch");
    auto data=static_cast<const u32*>(square.residues.contents);
    for (u32 j=0;j<3;++j) {
        Wide q=fields[j].q;
        Wide maximum=Wide(3)*L*t*t,minimum=-Wide(3)*(L-1)*t*t;
        check(data[2*(L*(j+1))-1]==maximum%q,"upper coefficient");
        check(data[2*L*j]==(minimum%q+q)%q,"lower coefficient");
    }
    verify(1,square.get(),exact(t,1));
    square.run(1,8);
    verify(9,square.get(),exact(t,9));
    negativeControls(square);
}
#endif

void replay() {
    Host host;
    Square square(host);
    square.seed();
    for (u32 i=0;i<24;i+=8) square.run(i,8);
    square.run(24,2);
    for (u32 i=26;i<=28;++i) {
        if (i!=26) square.run(i-1,1);
        fingerprint(square,i);
    }
    // Start both measurements on the identical dense base-11 residue.
    auto start=Clock::now();
    for (u32 i=28;i<92;i+=8) square.run(i,8);
    double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count()/64;
    std::printf("TIMED 64 %.8f\n",ms);
    fingerprint(square,92);
}
}

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    @autoreleasepool {
        try {
#if ENERGY
            if (argc==2 && std::string(argv[1])=="controls") {
                controls();
                return 0;
            }
#endif
            check(argc==1,"unexpected argument");
            replay();
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
