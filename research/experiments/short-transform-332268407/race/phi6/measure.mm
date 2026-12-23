#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <CommonCrypto/CommonDigest.h>

#include "values.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <random>
#include <stdexcept>

namespace {
using Buffer = id<MTLBuffer>;
using Kernel = id<MTLComputePipelineState>;
using Encoder = id<MTLComputeCommandEncoder>;
using Clock = std::chrono::steady_clock;
using u32 = uint32_t;
using u64 = uint64_t;
using Wide = __int128;
constexpr u32 L = 4718592;
constexpr u32 order = 6*L;
constexpr u32 highSize = order/4096;
constexpr u64 R = u64(1)<<32;
static_assert(L==256*256*72 && L*36==169869312 && order%4096==0);

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Pair {
    int32_t x,y;
    bool operator==(const Pair&) const = default;
};

struct Field {
    u32 q, real, imag;
    int32_t center(Wide x) const {
        x %= q;
        if (x > q/2) x -= q;
        if (x < -Wide(q/2)) x += q;
        return int32_t(x);
    }
    Pair product(Pair a, Pair b) const {
        return {center(Wide(a.x)*b.x-Wide(a.y)*b.y),
                center(Wide(a.y)*b.x+Wide(a.x)*b.y)};
    }
    Pair power(Pair x, u32 e) const {
        Pair result{1,0};
        while (e) {
            if (e&1) result=product(result,x);
            x=product(x,x);
            e>>=1;
        }
        return result;
    }
    Pair root(u32 e) const { return power({center(real),center(imag)},e); }
    Pair radix() const { return {center(R),0}; }
    Pair montRoot(u32 e) const { return product(root(e),radix()); }
    Pair inverse(int32_t a) const { return power({a,0},q-2); }
    void verify() const {
        check(q%4==3 && (q+1)%order==0 && q*(0u-q-2u)==1,"invalid field parameters");
        for (u64 d=3;d*d<=q;d+=2) check(q%d!=0,"composite field modulus");
        check(root(order)==Pair{1,0} && root(order/4)==Pair{0,1} &&
              root(order/3)!=Pair{1,0},"wrong primitive root");
        auto w = root(L);
        check(product(w,w)==Pair{center(Wide(w.x)-1),w.y} && w.y!=0,"invalid twist");
    }
};

constexpr Field fields[] = {
    {4076863487u,2193248192u,2894412758u},
    {4020240383u,631855059u,2401678456u},
    {3963617279u,2845823383u,379974566u}
};

struct Tables {
    Pair root256[256], root72[72], inTwist[256], outTwist[256];
    Pair w,unmix;
    Tables(Field f) {
        f.verify();
        // The loader first reduces a signed digit to x/R. Multiplication
        // by R^3 then leaves xR. The final multiply removes both R and L.
        auto r3=f.power(f.radix(),3);
        auto normalization=f.inverse(L);
        for (u32 i=0;i<256;++i) {
            root256[i]=f.montRoot(i*(order/256));
            u32 e=i*(L/256);
            inTwist[i]=f.product(f.root(e),r3);
            outTwist[i]=f.product(f.root(order-e),normalization);
        }
        for (u32 i=0;i<72;++i) root72[i]=f.montRoot(i*(order/72));
        Pair raw=f.root(L);
        w=f.montRoot(L);
        auto factor=f.product(f.inverse(raw.y),f.radix());
        unmix={f.center(-Wide(raw.x)*factor.x),factor.x};
    }
};

struct Host {
    id<MTLDevice> device;
    id<MTLCommandQueue> queue;
    id<MTLLibrary> library;
    Host() {
        device = MTLCreateSystemDefaultDevice();
        check(device,"no Metal device");
        queue = [device newCommandQueue];
        check(queue,"no Metal queue");
        NSError* error = nil;
        auto source = [NSMutableString new];
        for (NSString* file in @[@"field.metal", @"transform.metal", @"carry.metal"]) {
            auto part = [NSString stringWithContentsOfFile:file encoding:NSUTF8StringEncoding error:&error];
            if (!part) throw std::runtime_error(error.localizedDescription.UTF8String);
            [source appendFormat:@"%@\n",part];
        }
        library = [device newLibraryWithSource:source options:nil error:&error];
        if (!library) throw std::runtime_error(error.localizedDescription.UTF8String);
        std::printf("DEVICE %s\n",device.name.UTF8String);
    }

    Buffer allocate(size_t bytes) {
        auto result = [device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        check(result,"Metal buffer allocation failed");
        return result;
    }

    Kernel compile(NSString* name, u32 q=0, u32 pass=0) {
        NSError* error = nil;
        id<MTLFunction> function;
        if (q) {
            auto constants = [MTLFunctionConstantValues new];
            [constants setConstantValue:&q type:MTLDataTypeUInt atIndex:0];
            if ([name isEqualToString:@"columns"])
                [constants setConstantValue:&pass type:MTLDataTypeUInt atIndex:1];
            function = [library newFunctionWithName:name constantValues:constants error:&error];
            if (!function) throw std::runtime_error(error.localizedDescription.UTF8String);
        } else {
            function = [library newFunctionWithName:name];
            check(function,"missing carry function");
        }
        auto kernel = [device newComputePipelineStateWithFunction:function error:&error];
        if (!kernel) throw std::runtime_error(error.localizedDescription.UTF8String);
        check(kernel.threadExecutionWidth==32,"requires 32-lane SIMD");
        return kernel;
    }

    template<class Encode>
    double run(Encode encode) {
        @autoreleasepool {
            auto command = [queue commandBuffer];
            auto encoder = [command computeCommandEncoder];
            encode(encoder);
            [encoder endEncoding];
            [command commit];
            [command waitUntilCompleted];
            if (command.status != MTLCommandBufferStatusCompleted)
                throw std::runtime_error(command.error.localizedDescription.UTF8String);
            return 1000*(command.GPUEndTime-command.GPUStartTime);
        }
    }
};

void dispatch(Encoder encoder, Kernel kernel, u32 count, u32 block) {
    check(block<=kernel.maxTotalThreadsPerThreadgroup,"threadgroup too large");
    [encoder setComputePipelineState:kernel];
    [encoder dispatchThreads:MTLSizeMake(count,1,1) threadsPerThreadgroup:MTLSizeMake(block,1,1)];
}


void fieldTest(Host& h,Field f) {
    constexpr u32 count=4096;
    auto input=h.allocate(2*count*sizeof(Pair));
    auto output=h.allocate(4*count*sizeof(Pair));
    auto x=static_cast<Pair*>(input.contents);
    std::mt19937 rng(f.q);
    int32_t v=int32_t(f.q/2);
    int32_t edge[]={-v,1-v,-1,0,1,v-1,v};
    for (u32 j=0;j<count;++j) {
        if (j<2401) {
            x[2*j]={edge[j%7],edge[(j/7)%7]};
            x[2*j+1]={edge[(j/49)%7],edge[(j/343)%7]};
        } else {
            x[2*j]={f.center(rng()),f.center(rng())};
            x[2*j+1]={f.center(rng()),f.center(rng())};
        }
    }
    auto fn=h.compile(@"fieldChecks",f.q);
    h.run([&](Encoder enc){
        [enc setBuffer:input offset:0 atIndex:0];
        [enc setBuffer:output offset:0 atIndex:1];
        dispatch(enc,fn,count,128);
    });
    Pair inv=f.inverse(f.radix().x);
    auto actual=static_cast<Pair*>(output.contents);
    for (u32 i=0;i<count;++i) {
        auto a=x[2*i],b=x[2*i+1];
        check(actual[4*i]==Pair{f.center(Wide(a.x)+b.x),f.center(Wide(a.y)+b.y)},"addition");
        check(actual[4*i+1]==Pair{f.center(Wide(a.x)-b.x),f.center(Wide(a.y)-b.y)},"subtraction");
        check(actual[4*i+2]==f.product(f.product(a,b),inv),"product");
        check(actual[4*i+3]==f.product(f.product(a,a),inv),"square");
    }
    std::printf("PASS field %u %u\n",f.q,count);
}

struct Square {
    Host& host;
    Buffer digits,first,second,residues,carry,extra,flags;
    Buffer tables[3],roots[3];
    Kernel passes[3][5],split,normalize,finish;
    explicit Square(Host& h) : host(h) {
        for (u32 j=0;j<3;++j) {
            auto f=fields[j];
            Tables constants(f);
            tables[j]=h.allocate(sizeof(constants));
            std::memcpy(tables[j].contents,&constants,sizeof(constants));
            roots[j]=h.allocate((4096+highSize)*sizeof(Pair));
            auto data=static_cast<Pair*>(roots[j].contents);
            for (u32 i=0;i<4096;++i) data[i]=f.montRoot(i);
            for (u32 i=0;i<highSize;++i) data[i+4096]=f.montRoot(i*4096);
            for (u32 i=0;i<5;++i)
                passes[j][i]=h.compile(i==2 ? @"innerSquare" : @"columns",f.q,i);
        }
        split=h.compile(@"crtSplit");
        normalize=h.compile(@"carrySplit");
        finish=h.compile(@"carryFinish");
        digits=h.allocate(2*L*sizeof(int64_t));
        first=h.allocate(L*sizeof(Pair));
        second=h.allocate(L*sizeof(Pair));
        residues=h.allocate(3*L*sizeof(Pair));
        carry=h.allocate(2*L*sizeof(int64_t));
        extra=h.allocate(L*sizeof(Pair));
        flags=h.allocate(sizeof(u32));
        std::memset(flags.contents,0,flags.length);
    }

    void encode(Encoder enc) {
        for (u32 j=0;j<3;++j) {
            for (u32 i=0;i<5;++i) {
                if (i==2) {
                    [enc setBuffer:second offset:0 atIndex:0];
                    [enc setBuffer:tables[j] offset:0 atIndex:1];
                    dispatch(enc,passes[j][i],2048*288,288);
                    continue;
                }
                auto input=i==0 ? digits : i==3 ? second : first;
                auto output=i==4 ? residues : i==1 ? second : first;
                [enc setBuffer:input offset:0 atIndex:0];
                [enc setBuffer:output offset:(i==4 ? j*L*sizeof(Pair) : 0) atIndex:1];
                [enc setBuffer:tables[j] offset:0 atIndex:2];
                [enc setBuffer:roots[j] offset:0 atIndex:3];
                dispatch(enc,passes[j][i],L/8,256);
            }
        }
        [enc setBuffer:residues offset:0 atIndex:0];
        [enc setBuffer:digits offset:0 atIndex:1];
        [enc setBuffer:carry offset:0 atIndex:2];
        [enc setBuffer:flags offset:0 atIndex:3];
        dispatch(enc,split,L,256);
        [enc setBuffer:digits offset:0 atIndex:0];
        [enc setBuffer:carry offset:0 atIndex:1];
        [enc setBuffer:extra offset:0 atIndex:2];
        dispatch(enc,normalize,L,256);
        [enc setBuffer:digits offset:0 atIndex:0];
        [enc setBuffer:extra offset:0 atIndex:1];
        [enc setBuffer:flags offset:0 atIndex:2];
        dispatch(enc,finish,L,256);
    }

    void run(u32 firstStep,u32 count) {
        auto start=Clock::now();
        double gpu=host.run([&](Encoder enc){
            for (u32 i=0;i<count;++i) encode(enc);
        });
        auto wall=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        u32 bits=*static_cast<u32*>(flags.contents);
        std::printf("STEPS %u %u %.8f %.8f %u\n",firstStep,count,gpu/count,wall/count,bits);
        check(!bits,"coefficient or carry outside proven range");
    }

    mpz_class get() {
        auto p=static_cast<const int64_t*>(digits.contents);
        return values::asNumber(values::Digits(p,p+2*L));
    }

    void seed() {
        std::memset(digits.contents,0,digits.length);
        static_cast<int64_t*>(digits.contents)[0]=11;
    }
};

void verify(u32 step,const mpz_class& actual,const mpz_class& expected) {
    check(actual==expected,"GPU and GMP differ");
    check(actual>0 && actual<values::modulus(),"noncanonical state");
    std::vector<unsigned char> bytes((mpz_sizeinbase(actual.get_mpz_t(),2)+7)/8);
    size_t count=0;
    mpz_export(bytes.data(),&count,1,1,1,0,actual.get_mpz_t());
    check(bytes.size()==count,"bad length");
    unsigned char hash[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(bytes.data(),CC_LONG(bytes.size()),hash);
    std::printf("PASS GMP %u %zu ",step,count);
    for (auto x:hash) std::printf("%02x",x);
    std::puts("");
}

void benchmark() {
    Host host;
    for (auto field:fields) fieldTest(host,field);
    Square test(host);
    test.seed();
    test.run(0,1);
    check(test.get()==121,"seed square failed");
    test.run(1,7);
    test.run(8,8);
    test.run(16,8);
    test.run(24,2);
    mpz_class oracle;
    mpz_ui_pow_ui(oracle.get_mpz_t(),11,1ul<<26);
    verify(26,test.get(),oracle);
    for (u32 i=27;i<=28;++i) {
        test.run(i-1,1);
        oracle=values::square(oracle);
        verify(i,test.get(),oracle);
    }
}
} // namespace

int main() {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    @autoreleasepool {
        try {
            benchmark();
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
