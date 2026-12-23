// Fixed-width test for generalized Fermat verification and checkpoint recovery.
#include <chrono>
#include <future>
#include <utility>

#define QUARTET_LAZY
#define main archived_quartet_main
#include "quartet_bench.cu"
#undef main
#include "gfn_bridge.cuh"

bool verify_product(const uint32_t*, const uint32_t*, const uint32_t*);

namespace gfn {
using transform::W;
using transform::Field;
using transform::allocate;
using transform::butterfly;
using transform::check;
using transform::columns;
using transform::fields;
using transform::reorder;
using transform::words;
using quartet_schedule::prefix;
constexpr int length = transform::size;
constexpr size_t bytes = words*sizeof(U);
constexpr int width = 16;
constexpr int transitions = 5;  // Five transitions within one checked interval.

constexpr U chunk(int i) {
    return (prefix.blocks[i/4] >> (48-16*(i%4))) & 0xffffu;
}
static_assert(prefix.first == 0x1193fac3 && chunk(0) == 0xbc1e && chunk(1) == 0x30b7
              && chunk(2) == 0x540c && chunk(3) == 0xe3e6 && chunk(4) == 0x3831);

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Reuse both packed permutations. Every reorder starts with a barrier,
// so the same shared array can serve the two operands successively.
__device__ __forceinline__ void forward(U* x, U* temp, int row, int lane, Field f, const U* w) {
    butterfly<4,false,true>(x,f,w,row,1024);
    reorder<256,16,1>(x,temp,lane);
    butterfly<4,false,true>(x,f,w,row*16+lane/16,16384);
    reorder<16,1,1>(x,temp,lane);
    butterfly<3,false,true>(x,f,w,row*256+lane,262144);
}

__global__ void product_middle(U* lhs, const U* rhs, const U* table) {
    __shared__ U temp[4096];
    const int lane = threadIdx.x;
    const int pos = blockIdx.y*length + blockIdx.x*4096 + lane;
    const int row = 1024+(blockIdx.x%64)*16+blockIdx.x/64;
    const int start = row*256+lane;
    const Field f{transform::moduli[blockIdx.y]};
    const U* w = table+blockIdx.y*length;
    U x[16], y[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) {
        x[i] = lhs[pos+i*256];
        y[i] = rhs[pos+i*256];
    }
    forward(x,temp,row,lane,f,w);
    forward(y,temp,row,lane,f,w);
    // (a +/- wb)(c +/- wd), followed by the first inverse butterfly.
    // Packed roots store w^2 with alternating sign, in Montgomery form.
    #pragma unroll
    for (int pair = 0; pair < 8; ++pair) {
        const U a = x[2*pair], b = x[2*pair+1];
        const U c = y[2*pair], d = y[2*pair+1];
        const U parent = w[start+(3+pair/2)*262144];
        const U ac = f.mul(a,c);
        const U bd = f.mul(f.mul(b,d),parent);
        const U even = pair%2 ? f.sub(ac,bd) : f.add(ac,bd);
        const U odd = f.add(f.mul(a,d),f.mul(b,c));
        x[2*pair] = f.add(even,even);
        x[2*pair+1] = f.add(odd,odd);
    }
    butterfly<3,true,true>(x,f,w,start,262144);
    reorder<1,16,1>(x,temp,lane);
    butterfly<4,true,true>(x,f,w,row*16+lane/16,16384);
    reorder<16,256,1>(x,temp,lane);
    butterfly<4,true,true>(x,f,w,row,1024);
    #pragma unroll
    for (int i = 0; i < 16; ++i) lhs[pos+i*256] = x[i];
}

void copy(U* dst, const U* src) {
    check(cudaMemcpyAsync(dst,src,bytes,cudaMemcpyDeviceToDevice));
}

void constant(U* dst, U value) {
    check(cudaMemset(dst,0,bytes));
    for (int i = 0; i < fields; ++i)
        check(cudaMemcpy(dst+i*length,&value,sizeof(value),cudaMemcpyHostToDevice));
}

std::vector<U> read(const U* src) {
    std::vector<U> host(words);
    check(cudaMemcpy(host.data(),src,bytes,cudaMemcpyDeviceToHost));
    return host;
}

template<class Action>
double milliseconds(Action action) {
    cudaEvent_t start, stop;
    check(cudaEventCreate(&start));
    check(cudaEventCreate(&stop));
    check(cudaEventRecord(start));
    action();
    check(cudaEventRecord(stop));
    check(cudaEventSynchronize(stop));
    float ms;
    check(cudaEventElapsedTime(&ms,start,stop));
    check(cudaEventDestroy(start));
    check(cudaEventDestroy(stop));
    return ms;
}

struct Wide : transform::Engine<true> {
    U* second = allocate(words);

    void multiply(U* dst, const U* x, const U* y) {
        // The inverse returns coefficients scaled by length/2^32.
        columns<false,true><<<dim3(512,fields),512>>>(work,x,table);
        columns<false,true><<<dim3(512,fields),512>>>(second,y,table);
        product_middle<<<dim3(1024,fields),256>>>(work,second,table);
        columns<true,true><<<dim3(512,fields),512>>>(work,work,table);
        constexpr int threads = quartet_carry::threads;
        constexpr int blocks = (length+threads-3)/(threads-2);
        quartet_carry::carry<1024><<<blocks,threads>>>(work,dst);
        check(cudaGetLastError());
    }

    void squares(U* x, int count) {
        U* saved = input;
        input = x;
        for (int i = 0; i < count; ++i) step(1);
        input = saved;
    }

    void correction(U* dst, U exponent) {
        // Leading one is implicit, with the remaining bits processed MSB first.
        U* saved = input;
        input = dst;
        seed();
        U bit = 1;
        while (bit <= exponent/2) bit <<= 1;
        for (bit >>= 1; bit; bit >>= 1) step((exponent & bit) ? 3 : 1);
        input = saved;
    }
};

template<class Engine>
void advance(Engine& engine, U bits, int count) {
    for (int i = count-1; i >= 0; --i) engine.step(((bits >> i) & 1) ? 3 : 1);
}

struct Trial {
    lazy::Engine<lazy::Shoup,true> fast;
    Wide wide;
    U* error = allocate(1);
    U* checkpoint = allocate(words);
    uint8_t* parity;
    U* sample[transitions+1];
    U* acc = allocate(words);
    U* left = allocate(words);
    U* right = allocate(words);
    U* factor = allocate(words);

    Trial() {
        check(cudaMalloc(&parity,length));
        check(cudaMemset(error,0,sizeof(U)));
        for (auto& x : sample) x = allocate(words);
    }

    U status() {
        U flags;
        check(cudaMemcpy(&flags,error,sizeof(flags),cudaMemcpyDeviceToHost));
        check(cudaMemset(error,0,sizeof(U)));
        return flags;
    }

    bool equal(const U* x, const U* y) {
        compare(x,y,error);
        const U flags = status();
        require(!(flags & ~4u), "invalid representation");
        return flags == 0;
    }

    void capture(U* dst) {
        widen(dst,fast.input,fast.parity,error);
        require(status() == 0, "invalid lazy output");
    }

    void restore() {
        copy(fast.input,checkpoint);
        check(cudaMemcpyAsync(fast.parity,parity,length,cudaMemcpyDeviceToDevice));
        capture(acc);
        require(equal(acc,sample[0]), "checkpoint mismatch");
    }

    void controls() {
        uint8_t bit;
        check(cudaMemcpy(&bit,fast.parity,1,cudaMemcpyDeviceToHost));
        check(cudaMemset(fast.parity,bit^1,1));
        widen(acc,fast.input,fast.parity,error);
        require(status() == 1, "missed parity fault");
        check(cudaMemset(fast.parity,bit,1));
        check(cudaMemset(acc,0,bytes));
        require(equal(acc,nullptr), "zero terminal escaped");
        check(cudaMemset(acc+words-1,255,sizeof(U)));
        compare(acc,nullptr,error);
        require(status() & 2u, "missed invalid field");
        std::puts("PASS parity malformed zero");
    }

    // Fresh wide arithmetic in every row. No inverse of a sample is needed.
    bool row(int k, bool injected) {
        copy(acc,sample[1]);
        U exponent = chunk(0);
        for (int i = 1; i < transitions; ++i) {
            exponent = (exponent << k) + chunk(i);
            if (i < transitions-1) {
                wide.squares(acc,k);
                wide.multiply(acc,acc,sample[i+1]);
            }
        }
        const U expected[] = {154872,1087429,13718601};
        require(exponent == expected[k], "correction bits changed");
        const int shift = width+k*(transitions-1);
        copy(right,sample[0]);
        const U* lhs = sample[transitions];
        if (k < 2) {
            // Form J^(2^16 - 2^k) X0^(2^shift) with 15 trailing squarings.
            wide.squares(right,shift-(width-1));
            wide.multiply(right,right,acc);
            for (int bit = width-2; bit >= 0; --bit) {
                wide.squares(right,1);
                if (bit >= k) wide.multiply(right,right,acc);
            }
        } else {
            copy(left,acc);
            wide.squares(left,k);
            wide.multiply(left,left,lhs);
            lhs = left;
            wide.squares(right,shift-width);
            wide.multiply(right,right,acc);
            wide.squares(right,width);
        }
        wide.correction(factor,exponent);
        wide.multiply(right,right,factor);
        const bool pass = equal(lhs,right);
        if (injected && k != 0) {
            constant(factor,k == 1 ? 3 : 27);
            wide.multiply(right,right,factor);
            require(equal(lhs,right), "wrong fault ratio");
        }
        return pass;
    }

    U failures(bool injected) {
        if (equal(sample[transitions],nullptr)) return 8;
        U mask = 0;
        for (int k = 0; k < 3; ++k)
            if (!row(k,injected)) mask |= 1u << k;
        return mask;
    }

    void run_span(bool inject) {
        for (int i = 0; i < transitions; ++i) {
            const U bits = chunk(i) ^ U(inject && i >= transitions-2);
            advance(fast,bits,width);
            capture(sample[i+1]);
        }
    }

    void recovery() {
        restore();
        run_span(true);
        require(!equal(sample[transitions],wide.input), "fault left endpoint unchanged");
        const U mask = failures(true);
        require(mask == 6, "wrong failed rows");
        std::printf("FAULT mask %u ratios 1 3 27\n",mask);
        const double recovery_ms = milliseconds([&] {
            restore();
            run_span(false);
            require(failures(false) == 0, "failed recovery");
            require(equal(sample[transitions],wide.input), "recovered endpoint differs");
        });
        std::printf("RECOVERY %.6f\n",recovery_ms);
    }

    void rates() {
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 2; ++j) {
                const bool mixed = (i%2 == j);
                const W pattern = mixed ? prefix.blocks[i+1] : 0;
                double lazy_ms, wide_ms;
                if (i%2 == 0) {
                    lazy_ms = transform::timed(fast,pattern);
                    wide_ms = transform::timed(wide,pattern);
                } else {
                    wide_ms = transform::timed(wide,pattern);
                    lazy_ms = transform::timed(fast,pattern);
                }
                capture(acc);
                require(equal(acc,wide.input), "timed endpoints differ");
                std::printf("%s %d %.6f %.6f\n",mixed ? "MIXED" : "PLAIN",i,lazy_ms,wide_ms);
            }
            const int count = 16;
            const double product_ms = milliseconds([&] {
                for (int n = 0; n < count; ++n) wide.multiply(left,acc,sample[3]);
            })/count;
            wide.multiply(right,sample[3],acc);
            require(equal(left,right), "batch product mismatch");
            const double widen_ms = milliseconds([&] {
                for (int n = 0; n < count; ++n) widen(acc,fast.input,fast.parity,error);
            })/count;
            const double equal_ms = milliseconds([&] {
                for (int n = 0; n < count; ++n) compare(acc,wide.input,error);
            })/count;
            require(status() == 0, "timed conversion or comparison failed");
            std::printf("AUX %d %.6f %.6f %.6f\n",i,product_ms,widen_ms,equal_ms);
        }
    }

    void run() {
        wide.seed();
        advance(wide,prefix.first >> 1,27);
        auto before = read(wide.input);
        wide.step(quartet_schedule::multiplier);
        auto after = read(wide.input);
        advance(fast,prefix.first,28);
        capture(sample[0]);
        require(equal(sample[0],wide.input), "seed differs");
        copy(checkpoint,fast.input);
        check(cudaMemcpyAsync(parity,fast.parity,length,cudaMemcpyDeviceToDevice));
        controls();
        const double span_ms = milliseconds([&] { run_span(false); });
        for (int i = 0; i < transitions; ++i) {
            advance(wide,chunk(i),width);
            require(equal(sample[i+1],wide.input), "sample differs");
        }
        std::puts("PASS wide 28 44 60 76 92 108");
        require(!equal(sample[3],sample[4]), "product inputs coincide");
        wide.multiply(left,sample[3],sample[4]);
        auto x = read(sample[3]), y = read(sample[4]), z = read(left);
        auto oracle = std::async(std::launch::async,[&] {
            const auto start = std::chrono::steady_clock::now();
            require(verify_product(x.data(),y.data(),z.data()), "GMP unequal product failed");
            require(verify_prefix(before.data(),after.data()), "GMP seed failed");
            return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        });
        copy(right,sample[3]);
        wide.multiply(right,sample[4],right);
        require(equal(left,right), "reversed or aliased product differs");
        wide.multiply(left,sample[3],sample[3]);
        copy(right,sample[3]);
        wide.squares(right,1);
        require(equal(left,right), "diagonal differs from square");
        std::puts("PASS reverse alias square");
        const double check_ms = milliseconds([&] {
            require(failures(false) == 0, "clean rows failed");
        });
        std::printf("CLEAN %.6f %.6f\n",span_ms,check_ms);
        check(cudaMemset(sample[transitions],0,bytes));
        require(failures(false) == 8, "zero endpoint accepted");
        recovery();
        rates();
        std::printf("GMP %.6f\n",oracle.get());
    }
};
} // namespace gfn

#ifndef GFN_EMBED_ENGINES
int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u\n",device.name,device.major,device.minor,quartet_radix::D);
    gfn::Trial trial;
    trial.run();
    std::puts("PASS GFN");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
#endif
