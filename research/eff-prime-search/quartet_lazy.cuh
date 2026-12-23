#pragma once
#include "quartet_lazy_carry.cuh"

bool verify_equivalent(const uint32_t* old_fields, const uint32_t* new_fields,
                       const uint8_t* parity);

namespace lazy {
using transform::U;
using transform::W;
using transform::fields;
using transform::size;
using transform::words;
using transform::check;
using transform::allocate;
using transform::reorder;
using transform::timed;

// The folded last butterfly only uses the square of its twiddle.
// The remaining roots therefore need order 2^22 instead of 2^23.
constexpr int length = size/2;
constexpr U primes[] = {998244353,985661441,943718401,935329793,918552577,897581057};
constexpr U roots[] = {267099868,79986183,754500478,86363943,86995699,523358721};
__constant__ U moduli[fields];

// Signed Montgomery butterflies. The input to raw has magnitude <= 2q
// in the first operand and <= q in the second. Its magnitude is bounded
// by 2q^2/2^32 + q/2 < q, including the signed low-word correction.
struct Signed {
    using Root = int;
    int q;
    explicit __device__ Signed(U p) : q(p) {}

    static Root encode(U z, U p) { return (W(z)<<32)%p; }

    __device__ __forceinline__ int raw(int a, int b) const {
        int m = int(U(a)*U(b)*(2u-q));
        return __mulhi(a,b)-__mulhi(m,q);
    }
    __device__ __forceinline__ int reduce(int a) const {
        return a+(a < 0 ? q : -q);
    }
    template<bool Inverse>
    __device__ __forceinline__ void apply(U& a, U& b, int root) const {
        if (Inverse) {
            int x = int(a), y = int(b);
            a = reduce(x+y);
            b = raw(y-x,root);
        } else {
            int x = reduce(int(a)), y = raw(int(b),root);
            a = x+y;
            b = x-y;
        }
    }
    __device__ __forceinline__ void square(U& a, U& b, int root, bool negative) const {
        int x = reduce(int(a)), y = reduce(int(b));
        int yy = raw(raw(y,y),root);
        a = reduce(raw(x,x)+(negative ? -yy : yy));
        b = reduce(2*raw(x,y));
    }
    __device__ __forceinline__ U canonical(U a) const {
        return int(a)<0 ? a+q : a;
    }
};

// Shoup multiplication. k=floor(w*2^32/q) underestimates x*w/q after
// a high multiply by less than one quotient unit for any 32-bit x.
// Keep forward data in [0,4q) and inverse data in [0,2q).
struct Shoup {
    using Root = uint2;
    U q;
    explicit __device__ Shoup(U p) : q(p) {}

    static Root encode(U z, U p) { return make_uint2(z,U((W(z)<<32)/p)); }

    __device__ __forceinline__ U times(U a, Root w) const {
        return a*w.x-__umulhi(a,w.y)*q;
    }
    __device__ __forceinline__ U reduce(U a) const { return min(a,a-2*q); }
    __device__ __forceinline__ U product(U a, U b) const {
        U m = a*b*(2u-q);
        return __umulhi(a,b)+q-__umulhi(m,q);
    }
    template<bool Inverse>
    __device__ __forceinline__ void apply(U& a, U& b, Root root) const {
        if (Inverse) {
            U diff = b+2*q-a;
            a = reduce(a+b);
            b = times(diff,root);
        } else {
            U x = reduce(a), y = times(b,root);
            a = x+y;
            b = x+2*q-y;
        }
    }
    __device__ __forceinline__ void square(U& a, U& b, Root root, bool negative) const {
        U x = reduce(a), y = reduce(b);
        U yy = times(product(y,y),root);
        a = reduce(product(x,x)+(negative ? 2*q-yy : yy));
        b = reduce(2*product(x,y));
    }
    __device__ __forceinline__ U canonical(U a) const { return min(a,a-q); }
};

template<class Field>
void prepare(typename Field::Root* dst, int field) {
    const U q = primes[field], psi = roots[field];
    if (q >= 1u<<30 || transform::power(psi,length,q) != q-1)
        throw std::runtime_error("invalid lazy field");
    std::vector<U> w(size);
    w[0] = 1;
    for (int span = 1; span < length; span *= 2) {
        const W t = transform::power(psi,length/(2*span),q);
        for (int j = 0; j < span; ++j) w[j+span] = w[j]*t % q;
    }
    transform::pack(w.data());
    for (int i = 0; i < length; ++i) dst[i] = Field::encode(w[i],q);
}

template<int Levels, bool Inverse, int Base, class Field>
__device__ __forceinline__ void run(U* x, Field f, const typename Field::Root* w, int start) {
    #pragma unroll
    for (int pass = 0; pass < Levels; ++pass) {
        int depth = Inverse ? Levels-1-pass : pass;
        int half = 8 >> depth;
        #pragma unroll
        for (int group = 0; group < (1 << depth); ++group) {
            int first = Inverse ? 3*Base-1-start : start;
            int sub = Inverse ? (1 << depth)-1-group : group;
            int index = Base >= 1024 ? first+((1 << depth)-1+sub)*Base : (first << depth)+sub;
            auto twiddle = w[index];
            #pragma unroll
            for (int i = 0; i < half; ++i) {
                int j = group*2*half+i;
                f.template apply<Inverse>(x[j],x[j+half],twiddle);
            }
        }
    }
}

// Save the final doubling for the CRT weights. The transform returns
// c*(size/2)/2^32 = c/2048 in every field.
template<class Field>
__device__ __forceinline__ void fold(U* x, Field f, const typename Field::Root* w, int start) {
    #pragma unroll
    for (int i = 0; i < 8; ++i)
        f.square(x[2*i],x[2*i+1],w[start+(3+i/2)*262144],i&1);
}

template<class Field, bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const typename Field::Root* table) {
    __shared__ U temp[8192];
    int lane = threadIdx.x;
    int pos = blockIdx.y*size + blockIdx.x*8 + (lane/8)*4096 + lane%8;
    Field f(moduli[blockIdx.y]);
    const auto* w = table+blockIdx.y*length;
    U x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = src[pos+i*64*4096];
    if (!Inverse) {
        run<2,false,1>(x,f,w,1);
        reorder<64,16,8>(x,temp,lane);
        run<4,false,4>(x,f,w,4+lane/128);
        reorder<16,1,8>(x,temp,lane);
        run<4,false,64>(x,f,w,64+lane/8);
    } else {
        run<4,true,64>(x,f,w,64+lane/8);
        reorder<1,16,8>(x,temp,lane);
        run<4,true,4>(x,f,w,4+lane/128);
        reorder<16,64,8>(x,temp,lane);
        run<2,true,1>(x,f,w,1);
    }
    #pragma unroll
    for (int i = 0; i < 16; ++i)
        dst[pos+i*64*4096] = Inverse ? f.canonical(x[i]) : x[i];
}

template<class Field, bool Paired, int Blocks>
__global__ void __launch_bounds__(256,Blocks) middle(U* data, const typename Field::Root* table) {
    __shared__ U temp[4096];
    int lane = threadIdx.x;
    // An inverse row reads the forward roots of the complementary row.
    // Schedule both together to give their large root tables a chance to hit L2.
    int block = blockIdx.x;
    if (Paired) block = (block >> 1) ^ ((block & 1) ? 1023 : 0);
    int pos = blockIdx.y*size + block*4096 + lane;
    int row = 1024+(block%64)*16+block/64;
    Field f(moduli[blockIdx.y]);
    const auto* w = table+blockIdx.y*length;
    U x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = data[pos+i*256];
    run<4,false,1024>(x,f,w,row);
    reorder<256,16,1>(x,temp,lane);
    run<4,false,16384>(x,f,w,row*16+lane/16);
    reorder<16,1,1>(x,temp,lane);
    run<3,false,262144>(x,f,w,row*256+lane);
    fold(x,f,w,row*256+lane);
    run<3,true,262144>(x,f,w,row*256+lane);
    reorder<1,16,1>(x,temp,lane);
    run<4,true,16384>(x,f,w,row*16+lane/16);
    reorder<16,256,1>(x,temp,lane);
    run<4,true,1024>(x,f,w,row);
    #pragma unroll
    for (int i = 0; i < 16; ++i) data[pos+i*256] = x[i];
}

template<class Field, bool Paired=false, int Blocks=3>
struct Engine {
    using Root = typename Field::Root;
    U* input = allocate(words);
    U* work = allocate(words);
    Root* table;
    uint8_t *parity, *next;

    Engine() {
        check(cudaMalloc(&parity,size));
        check(cudaMalloc(&next,size));
        check(cudaMalloc(&table,fields*length*sizeof(Root)));
        check(cudaMemcpyToSymbol(moduli,primes,sizeof(primes)));
        std::vector<Root> host(length);
        for (int field = 0; field < fields; ++field) {
            prepare<Field>(host.data(),field);
            check(cudaMemcpy(table+field*length,host.data(),length*sizeof(Root),cudaMemcpyHostToDevice));
        }
        check(cudaMemset(parity,0,size));
        check(cudaMemset(parity,1,1));
        check(cudaMemset(input,0,words*sizeof(U)));
        U three = 3;
        for (int field = 0; field < fields; ++field)
            check(cudaMemcpy(input+field*size,&three,sizeof(U),cudaMemcpyHostToDevice));
    }

    void step(unsigned multiplier) {
        columns<Field,false><<<dim3(512,fields),512>>>(work,input,table);
        middle<Field,Paired,Blocks><<<dim3(1024,fields),256>>>(work,table);
        columns<Field,true><<<dim3(512,fields),512>>>(work,work,table);
        carry_lazy(work,input,parity,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};

struct Comparison {
    transform::Engine<true> baseline;
    Engine<Shoup> shoup;
    Engine<Shoup,true> paired;
    Engine<Shoup,true,2> relaxed;
    std::vector<U> original, first, second;
    std::vector<uint8_t> bits, other;

    Comparison() : original(words), first(words), second(words), bits(size), other(size) {
        baseline.seed();
    }

    template<class Variant>
    void match(const Variant& variant) {
        check(cudaMemcpy(second.data(),variant.input,words*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(other.data(),variant.parity,size,cudaMemcpyDeviceToHost));
        if (first != second || bits != other) throw std::runtime_error("lazy kernels disagree");
    }

    void compare(int index) {
        baseline.read(original);
        check(cudaMemcpy(first.data(),shoup.input,words*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(bits.data(),shoup.parity,size,cudaMemcpyDeviceToHost));
        match(paired);
        match(relaxed);
        if (!verify_equivalent(original.data(),first.data(),bits.data()))
            throw std::runtime_error("old and new residues differ");
        std::printf("PASS agreement %d\n",index);
    }

    void advance(int factor) {
        baseline.step(factor);
        shoup.step(factor);
        paired.step(factor);
        relaxed.step(factor);
    }

    void measure(int order, W pattern, const char* label) {
        double elapsed[3];
        for (int bit = 63; bit >= 0; --bit) baseline.step((pattern>>bit)&1 ? 3 : 1);
        constexpr int orders[6][3] = {{0,1,2},{2,1,0},{1,2,0},{0,2,1},{2,0,1},{1,0,2}};
        for (int k : orders[order]) {
            if (k == 0) elapsed[k] = timed(shoup,pattern);
            if (k == 1) elapsed[k] = timed(paired,pattern);
            if (k == 2) elapsed[k] = timed(relaxed,pattern);
        }
        std::printf("%s %d %.6f %.6f %.6f\n",label,order,elapsed[0],elapsed[1],elapsed[2]);
    }
};

void benchmark() {
    Comparison c;
    constexpr U first = quartet_schedule::prefix.first;
    for (int bit = 27; bit > 0; --bit) c.advance((first>>bit)&1 ? 3 : 1);
    c.compare(27);
    std::vector<U> previous = c.original;
    c.advance(quartet_schedule::multiplier);
    c.compare(28);
    if (!verify_prefix(previous.data(),c.original.data())) throw std::runtime_error("GMP prefix mismatch");
    std::puts("PASS GMP");
    for (int i = 0; i < 6; ++i) {
        c.measure(i,quartet_schedule::prefix.blocks[i],"MIXED");
        if (i == 0 || i == 5) c.compare(28+64*(i+1));
    }
    // The pure squaring blocks measure the long all-zero suffix workload.
    for (int i = 0; i < 6; ++i) c.measure(i,0,"PLAIN");
    c.compare(796);
}
}
