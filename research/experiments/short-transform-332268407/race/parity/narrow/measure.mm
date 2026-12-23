#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <array>
#include <cstdio>
#include <cstring>
#include <random>
#include <stdexcept>

using U = uint64_t;
using I = int64_t;
using W = __int128;
struct Pair { U a,b; };
struct Small { int32_t x,y; };
struct Packed { Small x,y; };
constexpr size_t n = 1 << 20, unique = 128 * 64;
constexpr U p = (U(1)<<61)-1, q = (U(1)<<32)-(1<<23)-1, r = (U(1)<<32)-(1<<24)-1;
static_assert(sizeof(Pair)==16 && sizeof(Packed)==16);

void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}
U reduce(W x, U m) {
    W v = x % W(m);
    return U(v < 0 ? v + m : v);
}
Pair mul(Pair x, Pair y, U m) {
    return {reduce(W(x.a)*y.a-W(x.b)*y.b,m), reduce(W(x.a)*y.b+W(x.b)*y.a,m)};
}
Pair power(Pair x, unsigned e, U m) {
    Pair value{1,0};
    while (e) {
        if (e & 1) value = mul(value,x,m);
        x = mul(x,x,m);
        e >>= 1;
    }
    return value;
}
struct Field {
    U m;
    std::array<Pair,64> roots;
    Pair squareScale{64,0};
    Field(U mod, Pair root, U twoRoot) : m(mod) {
        auto test = power(root, 1<<22, m);
        check(test.a==m-1 && test.b==0,"wrong transform order");
        auto two = power({twoRoot,0},1<<23,m);
        check(two.a==2 && two.b==0,"wrong weight");
        for (unsigned i=0; i<64; ++i) roots[i] = power(root, i<<17, m);
        if (m < (U(1)<<32)) {
            Pair radix{(U(1)<<32)%m,0};
            Pair inverse = power(radix,unsigned(m-2),m);
            check(mul(radix,inverse,m).a==1,"invalid Montgomery radix");
            squareScale = mul(squareScale,inverse,m);
        }
    }
    Small scaled(unsigned i) const {
        auto center = [this](U a) {
            I x = I(reduce(W(a)<<32,m));
            return int32_t(m > INT32_MAX && x > I(m/2) ? x-I(m) : x);
        };
        return {center(roots[i].a),center(roots[i].b)};
    }
    // Compute the matrix product or cyclic square directly. The two
    // forward transforms in the square reverse the index and scale by 64.
    Pair dft(const Pair* src, unsigned idx, unsigned passes) const {
        if (passes == 4) return mul(src[idx],{4096,0},m);
        W re=0, im=0;
        for (unsigned i=0; i<64; ++i) {
            Pair factor = passes==2 ? src[(0u-idx-i)&63] : roots[(idx*i)&63];
            Pair term = mul(src[i],factor,m);
            re += term.a;
            im += term.b;
        }
        Pair y{reduce(re,m),reduce(im,m)};
        return passes==2 ? mul(y,squareScale,m) : y;
    }
};

Field mersenne(p, {1432599298006024432ULL,2211120836481154847ULL},36028797018963968ULL);
Field low(q, {2679662680,2984233997},2320017528);
Field high(r, {1308705685,3374529414},1353643756);
Field smaller(2046820351, {1923239307,662191796},1624626801);
Field larger(2063597567, {177841056,1107073641},1712940602);

unsigned rev6(unsigned v) {
    unsigned j=0;
    for (int bit=0; bit<6; ++bit) j = (j<<1) | ((v>>bit)&1);
    return j;
}
Pair expand(Small x, U m) { return {reduce(x.x,m),reduce(x.y,m)}; }
bool same(Pair x, Pair y, U m) { return x.a%m==y.a && x.b%m==y.b; }

struct Bench {
    id<MTLComputePipelineState> kernel;
    id<MTLBuffer> input, output, table;
    unsigned bits;
    const Field& field1;
    const Field& field2;
    const char *name;
    Bench(id<MTLDevice> dev, id<MTLLibrary> lib, unsigned width, unsigned passes)
        : bits(width), field1(bits==31 ? smaller : low), field2(bits==31 ? larger : high) {
        name = bits==61 ? "mersenne61" : (bits==31 ? "pair31" : "pair32");
        NSError *error = nil;
        auto constants = [MTLFunctionConstantValues new];
        [constants setConstantValue:&passes type:MTLDataTypeUInt atIndex:0];
        auto fn = [lib newFunctionWithName:[NSString stringWithUTF8String:name]
                           constantValues:constants error:&error];
        if (!fn) throw std::runtime_error(error.localizedDescription.UTF8String);
        kernel = [dev newComputePipelineStateWithFunction:fn error:&error];
        if (!kernel) throw std::runtime_error(error.localizedDescription.UTF8String);
        check(kernel.threadExecutionWidth==32,"requires 32-thread SIMD groups");
        input = [dev newBufferWithLength:n*16 options:MTLResourceStorageModeShared];
        output = [dev newBufferWithLength:n*16 options:MTLResourceStorageModeShared];
        table = [dev newBufferWithLength:32*16 options:MTLResourceStorageModeShared];
        check(input && output && table,"allocation failed");
        std::mt19937_64 rng(332268407);
        if (bits!=61) {
            for (size_t i=0; i<32; ++i)
                static_cast<Packed*>(table.contents)[i] = {field1.scaled(i),field2.scaled(i)};
            int32_t ends[] = {INT32_MIN,INT32_MAX,-1,1,0,INT32_MIN+1};
            auto* data = static_cast<int32_t*>(input.contents);
            for (size_t i=0; i<unique*4; ++i) {
                U mod = (i&2) ? field2.m : field1.m;
                if (bits==31) data[i] = i<64*4*4 ? (rng()&1 ? mod-1 : 0) : rng()%mod;
                else data[i] = i<64*4*4 ? ends[rng()%6] : int32_t(rng());
            }
        } else {
            for (size_t i=0; i<32; ++i)
                static_cast<Pair*>(table.contents)[i] = {4*mersenne.roots[i].a,4*mersenne.roots[i].b};
            U ends[] = {0,1,p-1,p,p+1,p+7};
            auto* data = static_cast<U*>(input.contents);
            for (size_t i=0; i<unique*2; ++i)
                data[i] = i<64*4*2 ? ends[rng()%6] : rng()%p;
        }
        auto* bytes = static_cast<char*>(input.contents);
        for (size_t i=unique; i<n; i*=2) std::memcpy(bytes+i*16,bytes,i*16);
    }

    double run(id<MTLCommandQueue> queue, int repetitions) {
        auto cmd = [queue commandBuffer];
        auto enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:kernel];
        [enc setBuffer:input offset:0 atIndex:0];
        [enc setBuffer:output offset:0 atIndex:1];
        [enc setBuffer:table offset:0 atIndex:2];
        for (int i=0; i<repetitions; ++i)
            [enc dispatchThreads:MTLSizeMake(n/2,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];
        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];
        if (cmd.status != MTLCommandBufferStatusCompleted)
            throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
        return (cmd.GPUEndTime-cmd.GPUStartTime)*1000/repetitions;
    }

    void verify(unsigned passes) {
        for (size_t offset=0; offset<unique; offset+=64) {
            auto* src = static_cast<Packed*>(input.contents)+offset;
            Pair first[64],second[64];
            if (bits!=61) {
                for (unsigned j=0;j<64;++j) {
                    first[j] = expand(src[j].x,field1.m);
                    second[j] = expand(src[j].y,field2.m);
                }
            }
            for (unsigned j=0; j<64; ++j) {
                unsigned k = rev6(j);
                if (bits!=61) {
                    auto y = static_cast<Packed*>(output.contents)[offset+j];
                    check(same(expand(y.x,field1.m),field1.dft(first,k,passes),field1.m),"first transform mismatch");
                    check(same(expand(y.y,field2.m),field2.dft(second,k,passes),field2.m),"second transform mismatch");
                } else {
                    auto y = static_cast<Pair*>(output.contents)[offset+j];
                    auto x = static_cast<Pair*>(input.contents)+offset;
                    check(same(y,mersenne.dft(x,k,passes),p),"M61 transform mismatch");
                }
            }
        }
        auto* bytes = static_cast<char*>(output.contents);
        for (size_t i=unique;i<n;i*=2)
            check(!std::memcmp(bytes,bytes+i*16,i*16),"transform replicas differ");
        std::printf("PASS %u %s %zu distinct transforms, %zu outputs\n",passes,name,unique/64,n);
    }
};

int main() {
    @autoreleasepool {
        try {
            auto dev = MTLCreateSystemDefaultDevice();
            check(dev,"no Metal device");
            NSError* error = nil;
            auto src = [NSString stringWithContentsOfFile:@"butterfly.metal" encoding:NSUTF8StringEncoding error:&error];
            if (!src) throw std::runtime_error(error.localizedDescription.UTF8String);
            auto lib = [dev newLibraryWithSource:src options:nil error:&error];
            if (!lib) throw std::runtime_error(error.localizedDescription.UTF8String);
            auto queue = [dev newCommandQueue];
            std::printf("DEVICE %s\n",dev.name.UTF8String);
            for (unsigned passes : {1u,2u,4u}) {
                Bench baseline(dev,lib,61,passes), pair(dev,lib,32,passes), shortPair(dev,lib,31,passes);
                Bench* items[] = {&baseline,&pair,&shortPair};
                for (auto* item : items) {
                    item->run(queue,1);
                    item->verify(passes);
                }
                for (auto* item : items) item->run(queue,24);
                for (int i=0;i<12;++i) {
                    for (int j=0;j<3;++j) {
                        auto& item = *items[(i + (i%2 ? 2*j : j)) % 3];
                        double time = item.run(queue,8);
                        std::printf("MS %u %d %s %.8f\n",passes,i,item.name,time);
                    }
                }
                for (auto* item : items) item->verify(passes);
            }
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
