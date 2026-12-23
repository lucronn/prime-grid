#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "values.h"
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <random>
#include <utility>

namespace {
using Buffer = id<MTLBuffer>;
using Kernel = id<MTLComputePipelineState>;
using Encoder = id<MTLComputeCommandEncoder>;
using Clock = std::chrono::steady_clock;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 n = 1 << 22;
constexpr u32 N = 2*n;
constexpr u64 R = u64(1)<<32;
static_assert(N==values::detail::count);

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Complex {
    u32 a, b;
    bool operator==(const Complex&) const = default;
};

struct Field {
    u32 q, t;
    Complex z;

    Complex mul(Complex x, Complex y) const {
        return {u32((u64(x.a)*y.a + u64(x.b)*(q-y.b)) % q),
                u32((u64(x.b)*y.a + u64(x.a)*y.b) % q)};
    }

    Complex power(Complex x, u32 exponent) const {
        Complex v{1,0};
        while (exponent) {
            if (exponent & 1) v = mul(v,x);
            x = mul(x,x);
            exponent >>= 1;
        }
        return v;
    }

    u32 power(u32 a, u32 exponent) const {
        return power({a,0},exponent).a;
    }
};

constexpr Field fields[] = {
    {2046820351u,1624626801u,{238992845u,1615379372u}},
    {2063597567u,1712940602u,{1920860464u,658789910u}},
    {2147483647u,16u,{1260398854u,788789838u}}
};

struct Tables {
    Complex root256[256], low[2048], high[2048];
    u32 weights[6144];

    Tables(Field f, bool inverse) {
        check(f.power(f.z,n/4)==Complex{0,1},"bad primitive root");
        check(f.power(f.t,N)==2,"bad weight base");
        check(f.q*(0u-f.q-2u)==1,"bad Montgomery inverse");
        Complex radix{u32(R%f.q),0};
        for (u32 i=0;i<256;++i)
            root256[i] = f.mul(f.power(f.z,i*(n/256)),radix);
        for (u32 i=0;i<2048;++i) {
            low[i] = f.mul(f.power(f.z,i),radix);
            high[i] = f.mul(f.power(f.z,i<<11),radix);
        }

        // Input digit x first reduces to x/R, so x*w needs w*R^2.
        // The inverse has accumulated 4*n/R times the true coefficient.
        u32 t = inverse ? f.power(f.t,f.q-2) : f.t;
        u32 scale = f.mul(radix,radix).a;
        if (inverse) scale = u32(u64(scale)*f.power(4*n,f.q-2)%f.q);
        for (u32 i=0; i<2048; ++i)
            weights[i] = u32(u64(f.power(t,i))*scale%f.q);
        for (u32 i=0; i<4096; ++i)
            weights[i+2048] = u32(u64(f.power(t,i<<11))*radix.a%f.q);
    }
};
static_assert(sizeof(Tables)==59392);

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
        for (NSString* file in @[@"transform.metal", @"carry.metal"]) {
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

void testSquares(Host& host, Field field) {
    constexpr u32 count = 4096;
    u32 q = field.q;
    Buffer buffer = host.allocate(count*sizeof(Complex));
    auto data = static_cast<Complex*>(buffer.contents);
    std::array<Complex,count> expected;
    std::mt19937 random(q);
    Complex inverse{field.power(u32(R%q),q-2),0};
    for (u32 i=0;i<count;++i) {
        Complex p{u32(random()%q),u32(random()%q)};
        if (i<2048) p = {q-1-(i&15), q/2+(i>>4)-64};
        if (i==0) p = {q-1,1314974902};
        if (i==1) p = {q-1,1023410181};
        if (i==2) p = {q-1,1031798799};
        if (i==3) p = {q-1,q-1};
        if (i==4) p = {0,q-1};
        data[i] = p;
        expected[i] = field.mul(field.mul(p,p),inverse);
    }
    auto fn = host.compile(@"squareCases",q);
    host.run([&](Encoder enc) {
        [enc setBuffer:buffer offset:0 atIndex:0];
        dispatch(enc,fn,count,128);
    });
    check(std::equal(expected.begin(),expected.end(),data),"square regression");
    std::printf("PASS reduction %u %u\n",q,count);
}

u32 pairLocation(u32 d) {
    return ((d & 2040)<<11) | ((d>>11)<<3) | (d&7);
}

struct Square {
    Host& host;
    Buffer current, next, first, residues, scratch, counters;
    Buffer tables[3][2];
    Kernel transforms[3][3], carry, finish;
    explicit Square(Host& h) : host(h) {
        for (u32 field=0; field<3; ++field) {
            Field f = fields[field];
            for (u32 inverse : {0u,1u}) {
                Tables constants(f,inverse);
                tables[field][inverse] = h.allocate(sizeof(Tables));
                std::memcpy(tables[field][inverse].contents,&constants,sizeof(constants));
            }
            for (u32 step=0; step<3; ++step)
                transforms[field][step] = h.compile(step==1 ? @"innerSquare" : @"columns",f.q,step);
        }
        carry = h.compile(@"crtCarry");
        finish = h.compile(@"crtFinish");
        current = h.allocate(N*sizeof(int64_t));
        next = h.allocate(N*sizeof(int64_t));
        first = h.allocate(n*sizeof(Complex));
        residues = h.allocate(3*N*sizeof(u32));
        scratch = h.allocate((n/32)*sizeof(int64_t));
        counters = h.allocate(2*sizeof(u32));
    }

    void reset(const values::Digits& digits) {
        check(digits.size()==N,"bad input digit count");
        auto data = static_cast<int64_t*>(current.contents);
        for (u32 d=0;d<n;++d)
            std::copy_n(&digits[2*d],2,data+2*pairLocation(d));
        std::memset(counters.contents,0,counters.length);
    }

    mpz_class result() {
        auto digits = static_cast<const int64_t*>(current.contents);
        values::Digits output(N);
        for (u32 d=0;d<n;++d)
            std::copy_n(digits+2*pairLocation(d),2,&output[2*d]);
        return values::asNumber(output);
    }

    void guard() {
        auto counts = static_cast<const u32*>(counters.contents);
        std::printf("GUARDS %u %u\n",counts[0],counts[1]);
        check(!counts[0] && !counts[1],"parity or range guard failed");
    }

    void stage(Encoder enc, u32 index) {
        if (index<9) {
            u32 plane = index/3, pass = index%3;
            auto kernel = transforms[plane][pass];
            if (pass==1) {
                [enc setBuffer:first offset:0 atIndex:0];
                [enc setBuffer:tables[plane][0] offset:0 atIndex:1];
                dispatch(enc,kernel,1024*512,512);
                return;
            }
            auto src = pass==0 ? current : first;
            auto dst = pass==2 ? residues : first;
            size_t offset = pass==2 ? plane*N*sizeof(u32) : 0;
            [enc setBuffer:src offset:0 atIndex:0];
            [enc setBuffer:dst offset:offset atIndex:1];
            [enc setBuffer:tables[plane][pass==2] offset:0 atIndex:2];
            dispatch(enc,kernel,n/8,256);
        } else if (index==9) {
            [enc setBuffer:residues offset:0 atIndex:0];
            [enc setBuffer:current offset:0 atIndex:1];
            [enc setBuffer:next offset:0 atIndex:2];
            [enc setBuffer:scratch offset:0 atIndex:3];
            [enc setBuffer:counters offset:0 atIndex:4];
            dispatch(enc,carry,n,256);
        } else {
            [enc setBuffer:next offset:0 atIndex:0];
            [enc setBuffer:scratch offset:0 atIndex:1];
            dispatch(enc,finish,n/32,256);
            std::swap(current,next);
        }
    }

    void single() {
        for (u32 i=0;i<11;++i) {
            double ms = host.run([&](Encoder enc){ stage(enc,i); });
            std::printf("STAGE %u %.8f\n",i,ms);
        }
        guard();
    }

    void measure() {
        for (u32 sample=0; sample<8; ++sample) {
            auto start = Clock::now();
            double gpu = host.run([&](Encoder enc){
                for (int j=0; j<8; ++j)
                    for (u32 i=0; i<11; ++i) stage(enc,i);
            });
            double wall = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            std::printf("GROUP %u %.8f %.8f\n",sample,gpu/8,wall/8);
            guard();
        }
    }
};

mpz_class importCheckpoint(const char* path) {
    std::ifstream stream(path,std::ios::binary);
    std::vector<uint8_t> raw(values::detail::bytes);
    check(bool(stream.read(reinterpret_cast<char*>(raw.data()),raw.size())) &&
          stream.peek()==std::char_traits<char>::eof(),"invalid reference length");
    mpz_class result;
    mpz_import(result.get_mpz_t(),raw.size(),1,1,1,0,raw.data());
    return result;
}
} // namespace

int main(int argc, char** argv) {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    @autoreleasepool {
        try {
            check(argc==3,"expected input and reference checkpoints");
            Host host;
            for (auto field : fields) testSquares(host,field);
            Square test(host);
            auto input = values::load(argv[1]);
            auto prior = importCheckpoint(argv[1]);
            check(values::asNumber(input)==prior,"input decoding failed");
            test.reset(input);
            test.single();
            check(test.result()==values::square(prior),"single square differed from GMP");
            std::puts("PASS single GMP");
            test.reset(input);
            test.measure();
            check(test.result()==importCheckpoint(argv[2]),"64 squares differed from GMP");
            std::puts("PASS 64 GMP");
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
