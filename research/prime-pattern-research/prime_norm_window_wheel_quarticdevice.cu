// Matched full-size quartic square trials for sm_75.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#include "prime_norm_window_wheel_quarticdevicecarry.cuh"

#ifdef QUARTIC_HOST_TEST
#include "prime_norm_window_wheel_quarticcarry.hpp"
#ifdef QUARTIC_PANEL
#include "prime_norm_window_wheel_quarticpanel.hpp"
#endif
#define BOTH inline
#else
#include <cuda_runtime.h>
#include <dlfcn.h>
#define BOTH __host__ __device__ __forceinline__
#endif

namespace qgpu {
using U = unsigned long long;
using S = long long;
struct alignas(16) Pair { U x, y; };
struct Parameters {
    Pair rho;
    U roots[4], bases[4], inverse[4][4];
};
#if defined(QUARTIC_ODD)
#include "prime_norm_window_wheel_quarticoddparams.hpp"
#elif defined(QUARTIC_EVEN)
#include "prime_norm_window_wheel_quarticevenparams.hpp"
#else
#include "prime_norm_window_wheel_quarticdeviceparams.hpp"
#endif

constexpr int side = 512, length = side*side, sites = 6*length;
constexpr int count = 4*sites, planes = 12, exponent = carry_detail::quartic_a;
#if defined(QUARTIC_CHAIN)
constexpr U seed = 20261220678ULL;
constexpr int initial_top = 1;
#elif defined(QUARTIC_INNER) && !defined(QUARTIC_CONFIRM)
constexpr U seed = 20261220534ULL;
constexpr int initial_top = -1;
#elif defined(QUARTIC_PANEL)
constexpr U seed = 20261220493ULL+exponent;
constexpr int initial_top = carry_detail::quartic_v < 0 ? -1 : 1;
#elif defined(QUARTIC_STRESS)
constexpr U seed = 20261220492ULL;
constexpr int initial_top = 1;
#elif defined(QUARTIC_CONFIRM)
constexpr U seed = 20261220491ULL;
constexpr int initial_top = 1;
#elif defined(QUARTIC_OUTER)
constexpr U seed = 20261220490ULL;
constexpr int initial_top = -1;
#else
constexpr U seed = 20261220488ULL;
constexpr int initial_top = 1;
#endif

template<U P> BOTH constexpr U reciprocal() {
    U inv = 1;
    for (int i = 1; i < 64; i *= 2) inv *= 2-P*inv;
    return inv;
}

// Keep the enum inside the kernel. NVCC 13 cannot emit a host launch
// stub for an auto parameter containing a namespace-qualified enum.
enum SingleComparison : U {};
template<U modulus, bool single> BOTH constexpr auto arithmetic_modulus() {
    if constexpr (single) return SingleComparison(modulus);
    else return modulus;
}

template<auto P> BOTH U add(U a, U b) {
    U sum = a+b;
#ifdef QUARTIC_SINGLE
    if constexpr (std::is_same_v<decltype(P), SingleComparison>) {
        // a < P and a+b < 2P. The product path may supply b == P.
        // Subtracting P-a from b is borrow-free exactly when reduced < b.
        const U reduced = sum-P;
        return reduced < b ? reduced : sum;
    }
#endif
    return sum + ((sum < a || sum >= P) ? -P : 0);
}
template<U P> BOTH U sub(U a, U b) { return a-b + (a < b ? P : 0); }
#if defined(QUARTIC_LIMB) && QUARTIC_LIMB == 2
#include "prime_norm_window_wheel_quarticlimb.cuh"
template<auto P> BOTH U mul(U a, U b) { return limb_mul<P>(a,b); }
#else
template<U P> BOTH U mul(U a, U b) {
    constexpr U inv = reciprocal<P>();
    U m = a*b*inv;
    return sub<P>(carry_detail::mul_hi(a,b), carry_detail::mul_hi(m,P));
}
#endif

template<auto P> BOTH Pair add(Pair a, Pair b) { return {add<P>(a.x,b.x),add<P>(a.y,b.y)}; }
template<U P> BOTH Pair sub(Pair a, Pair b) { return {sub<P>(a.x,b.x),sub<P>(a.y,b.y)}; }
template<U P> BOTH Pair conj(Pair a) { return {a.x,sub<P>(0,a.y)}; }
template<U P> BOTH Pair times_i(Pair a) { return {sub<P>(0,a.y),a.x}; }
template<auto P> BOTH Pair mul(Pair a, U b) { return {mul<P>(a.x,b),mul<P>(a.y,b)}; }
template<auto P> BOTH Pair mul(Pair a, Pair b) {
    return {sub<P>(mul<P>(a.x,b.x),mul<P>(a.y,b.y)),
            add<P>(mul<P>(a.x,b.y),mul<P>(a.y,b.x))};
}

#ifdef QUARTIC_TURN
// The two rotation stages use exponents j*step up to 7*63.
// Since w^128 = i, diff[e+128] = Im(w^e) + Re(w^e).
struct Turn {
    U real[442], diff[570];
};
static_assert(sizeof(Turn) == 8096);

template<U P> Turn make_turn(const std::vector<Pair>& small) {
    if (small.size() != side || small[128].x || small[128].y != small[0].x)
        throw std::runtime_error("wrong quarter turn");
    Turn result{};
    for (unsigned i = 0; i < 442; ++i) result.real[i] = small[i].x;
    for (unsigned i = 0; i < 570; ++i) {
        Pair root = small[i%side];
        result.diff[i] = sub<P>(root.y,root.x);
    }
    return result;
}

template<bool inverse, auto P>
BOTH Pair turn_product(Pair value, unsigned e, const Turn* table) {
    U left = mul<P>(value.y,table->diff[e]);
    U right = mul<P>(value.x,table->diff[e+128]);
    if constexpr (inverse) {
        U common = mul<P>(add<P>(value.x,value.y),table->real[e]);
        return {add<P>(common,left),sub<P>(common,right)};
    } else {
        U common = mul<P>(sub<P>(value.x,value.y),table->real[e]);
        return {sub<P>(common,left),sub<P>(right,common)};
    }
}
#endif

template<auto P> BOTH Pair square(Pair z) {
    U xy = mul<P>(z.x,z.y);
    return {mul<P>(add<P>(z.x,z.y),sub<P>(z.x,z.y)),add<P>(xy,xy)};
}

// Three times the square in the cubic cyclic algebra.
template<U P> BOTH void center(Pair& x, Pair& y, Pair& z) {
    Pair sum = square<P>(add<P>(add<P>(x,y),z));
    Pair m = sub<P>(x,y), n = sub<P>(y,z);
    U low = sub<P>(m.x,m.y), high = add<P>(m.x,m.y);
    U a = mul<P>(low,high);
    U b = mul<P>(sub<P>(n.x,n.y),add<P>(n.x,n.y));
    U c = mul<P>(sub<P>(m.x,n.y),add<P>(m.y,n.x));
    U d = mul<P>(add<P>(m.x,n.y),sub<P>(m.y,n.x));
    U e = mul<P>(add<P>(low,n.x),add<P>(high,n.y));
    U w = sub<P>(c,d), delta = sub<P>(e,a);
    Pair r{sub<P>(a,b),add<P>(c,d)}, j{add<P>(b,w),sub<P>(add<P>(delta,delta),w)};
    Pair h = add<P>(r,j);
    x = add<P>(add<P>(sum,r),h);
    y = add<P>(sub<P>(sum,r),j);
    z = sub<P>(sub<P>(sum,j),h);
}

#ifndef QUARTIC_HOST_TEST
void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

template<class T> T* allocate(size_t n) {
    T* ptr = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&ptr), n*sizeof(T)));
    return ptr;
}

template<class T> T* upload(const std::vector<T>& values) {
    T* ptr = allocate<T>(values.size());
    check(cudaMemcpy(ptr,values.data(),values.size()*sizeof(T),cudaMemcpyHostToDevice));
    return ptr;
}
#else
template<class T> T* upload(const std::vector<T>& values) {
    T* ptr = new T[values.size()];
    std::copy(values.begin(),values.end(),ptr);
    return ptr;
}
#endif

template<U P> U encode(U x) { return U((__uint128_t(x) << 64) % P); }
template<U P> U power(U value, U k) {
    U result = encode<P>(1);
    for (; k; k >>= 1) {
        if (k&1) result = mul<P>(result,value);
        value = mul<P>(value,value);
    }
    return result;
}

#if defined(QUARTIC_BRIDGE) || defined(QUARTIC_TRIPLE) || defined(QUARTIC_SINGLE)
#define QUARTIC_SHEARS
struct alignas(16) TripleBridge { U tangent, sine; };
static_assert(sizeof(TripleBridge) == 16);

template<U P>
std::vector<TripleBridge> make_bridge(const std::vector<Pair>& middle) {
    if (middle.size() != length) throw std::runtime_error("wrong bridge size");
    // Invert all 1+c with one field inverse. Store the exclusive prefix
    // in the future tangent slot until the reverse pass reaches it.
    const U one = encode<P>(1);
    U product = one;
    std::vector<TripleBridge> result(length);
    for (int i = 0; i < length; ++i) {
        result[i] = {product,middle[i].y};
        product = mul<P>(product,add<P>(one,middle[i].x));
    }
    if (!product) throw std::runtime_error("bridge contains a half turn");
    U inverse = power<P>(product,P-2);
    for (int i = length-1; i >= 0; --i) {
        U reciprocal = mul<P>(result[i].tangent,inverse);
        result[i].tangent = mul<P>(middle[i].y,reciprocal);
        inverse = mul<P>(inverse,add<P>(one,middle[i].x));
    }
    if (inverse != one) throw std::runtime_error("bridge batch inverse");
    return result;
}

// For c²+d²=1, t=d/(1+c) gives 1-td=c. The three shears use
// only t and d. Negating both implements the conjugate rotation.
template<bool inverse, auto P>
BOTH Pair bridge_product(Pair z, unsigned index, const TripleBridge* table) {
    const TripleBridge factor = table[index];
    if constexpr (inverse) {
        z.x = add<P>(z.x,mul<P>(factor.tangent,z.y));
        z.y = sub<P>(z.y,mul<P>(factor.sine,z.x));
        z.x = add<P>(z.x,mul<P>(factor.tangent,z.y));
    } else {
        z.x = sub<P>(z.x,mul<P>(factor.tangent,z.y));
        z.y = add<P>(z.y,mul<P>(factor.sine,z.x));
        z.x = sub<P>(z.x,mul<P>(factor.tangent,z.y));
    }
    return z;
}

#endif

#ifdef QUARTIC_TRIPLE
struct PhaseGroup { Pair coeff[3][128]; };
static_assert(sizeof(PhaseGroup) == 6144);
template<U P> std::vector<PhaseGroup> make_diagonal(const std::vector<Pair>& phase);
#endif

struct View {
    U x[4], inverse[4][4];
    const U *entry, *exit;
    const Pair *small, *middle, *phase;
#ifdef QUARTIC_SHEARS
    const TripleBridge* bridge;
#endif
#ifdef QUARTIC_TRIPLE
    const PhaseGroup* diagonal;
#endif
#ifdef QUARTIC_TURN
    const Turn* turn;
#endif
#ifdef QUARTIC_INNER
    U gamma;
    const Pair* cubic_phase;
#endif
#ifdef QUARTIC_SHUFFLE
    const Pair* shuffled_phase;
#endif
#ifdef QUARTIC_SIXTEEN
    const Pair *signed_middle, *scaled_middle;
    const U* sixteen_phase;
#endif
};

#ifdef QUARTIC_SIXTEEN
template<U P> void prepare_sixteen(View& view, const std::vector<Pair>& powers, Pair rho);
#endif
#ifdef QUARTIC_SHUFFLE
template<U P> void prepare_shuffle(View& view, const std::vector<Pair>& phase);
#endif
#ifdef QUARTIC_INNER
template<U P> void prepare_cubic(View& view, const std::vector<Pair>& powers, U quarter);
#endif

// The tables are resident throughout the timed visits.
template<U P, bool positive, bool adjacent = false, bool full = false>
View prepare(const Parameters& param) {
    static_assert(!adjacent || positive);
    static_assert(!full || adjacent);
    View view{};
    std::vector<U> weights(count), back(count);
    std::vector<Pair> powers(length), small(side), middle(length), phase(length);
    U one = encode<P>(1);
    Pair rho{encode<P>(param.rho.x),encode<P>(param.rho.y)};
    Pair omega = mul<P>(rho,rho);
    omega = mul<P>(omega,omega);
    Pair current{one,0};
    for (int d = 0; d < length; ++d) {
        powers[d] = current;
        current = mul<P>(current,omega);
    }
    if (current.x != one || current.y || powers[length/4].y != one)
        throw std::runtime_error("binary root order");
    for (int i = 0; i < side; ++i) small[i] = powers[side*i];
    for (int x = 0; x < side; ++x)
        for (int u = 0; u < side; ++u) middle[x*side+u] = powers[x*u];
    U quarter = power<P>(encode<P>(4),P-2);
    for (int d = 0; d < length; ++d) {
        if constexpr (adjacent) {
            phase[d] = powers[d];
        } else if constexpr (positive) {
            phase[d] = mul<P>(add<P>(Pair{one,0},powers[(3*d)%length]),quarter);
        } else {
            phase[d] = current;
            current = mul<P>(current,rho);
        }
    }
    for (int k = 0; k < 4; ++k) {
        U x = encode<P>(param.roots[k]);
        view.x[k] = x;
        U step = mul<P>(encode<P>(param.bases[k]),power<P>(encode<P>(2),exponent/sites));
        U inv = power<P>(step,P-2);
        U weight = one;
        U bias = power<P>(mul<P>(encode<P>(3*length),mul<P>(x,x)),P-2);
        // The trace path absorbs the common Lagrange denominator for
        // each root into the existing exit weight.
        U numerator = one;
        if constexpr (adjacent && !full) {
            U factor = encode<P>(param.inverse[3][k]);
            bias = mul<P>(bias,factor);
            numerator = power<P>(factor,P-2);
        }
        for (int row = 0; row < 4; ++row)
            view.inverse[row][k] = mul<P>(encode<P>(param.inverse[row][k]),numerator);
        for (int j = 0; j < sites; ++j) {
            weights[k*sites+j] = encode<P>(weight);
            back[k*sites+j] = mul<P>(bias,1);
            weight = mul<P>(weight,step);
            bias = mul<P>(bias,inv);
            if (carry_detail::width(j) > exponent/sites) {
                weight = add<P>(weight,weight);
                bias = (bias>>1) + ((bias&1) ? (P>>1)+1 : 0);
            }
        }
        if (weight != (positive ? x : P-x)) throw std::runtime_error("twist");
    }
    view.entry = upload(weights);
    view.exit = upload(back);
    view.phase = upload(phase);
    view.small = upload(small);
#ifdef QUARTIC_TURN
    view.turn = upload(std::vector<Turn>{make_turn<P>(small)});
#endif
    view.middle = upload(middle);
#ifdef QUARTIC_SHEARS
    view.bridge = upload(make_bridge<P>(middle));
#endif
#ifdef QUARTIC_INNER
    prepare_cubic<P>(view,powers,quarter);
#endif
#ifdef QUARTIC_SIXTEEN
    prepare_sixteen<P>(view,powers,rho);
#endif
    return view;
}

template<U P> BOTH U project(const S* data, U root, int j) {
    U value = 0;
    for (int i = 3; i >= 0; --i) {
        S d = data[i*sites+j];
        value = add<P>(mul<P>(value,root),U(d)+(d < 0 ? P : 0));
    }
    return value;
}

// For c=j mod 3 and d=j mod 2^18 the unique j is d+b*2^18.
struct Address { int first, second, b; };
template<bool positive> BOTH Address address(int c, int d) {
    int b = (c+3-d%3)%3;
    int j = d+b*length;
    if constexpr (positive) return {2*j,(2*j+3)%sites,b};
    return {j,j+3*length,b};
}

template<U P, bool positive> BOTH Pair pack(View v, const S* digits, int root, int c, int d) {
    auto a = address<positive>(c,d);
    const U* weights = v.entry+root*sites;
    Pair z{mul<P>(project<P>(digits,v.x[root],a.first),weights[a.first]),
           mul<P>(project<P>(digits,v.x[root],a.second),weights[a.second])};
    if constexpr (!positive) {
        z = conj<P>(z);
        if (a.b == 1) z = times_i<P>(z);
        if (a.b == 2) z = sub<P>(Pair{0,0},z);
        z = mul<P>(z,v.phase[d]);
    }
    return z;
}

template<U P, bool positive>
BOTH void unpack(View v, Pair (&z)[4], U* output, int c, int d) {
    auto a = address<positive>(c,d);
    for (int k = 0; k < 4; ++k) {
        if constexpr (!positive) {
            z[k] = mul<P>(z[k],conj<P>(v.phase[d]));
            if (a.b == 1) z[k] = Pair{z[k].y,sub<P>(0,z[k].x)};
            if (a.b == 2) z[k] = sub<P>(Pair{0,0},z[k]);
            z[k] = conj<P>(z[k]);
        }
        z[k].x = mul<P>(z[k].x,v.exit[k*sites+a.first]);
        z[k].y = mul<P>(z[k].y,v.exit[k*sites+a.second]);
    }
    for (int row = 0; row < 4; ++row) {
        Pair result{0,0};
        for (int k = 0; k < 4; ++k) result = add<P>(result,mul<P>(z[k],v.inverse[row][k]));
        output[row*sites+a.first] = result.x;
        output[row*sites+a.second] = result.y;
    }
}

BOTH int transpose(int d) { return (d%side)*side+d/side; }

#ifdef QUARTIC_OUTER
#include "prime_norm_window_wheel_quartictrace.cuh"
#endif

template<U P> BOTH U half_mod(U x) {
    return (x>>1) + ((x&1) ? (P>>1)+1 : 0);
}

#ifdef QUARTIC_INNER
#include "prime_norm_window_wheel_quarticcubic.cuh"
#endif

template<U P, bool positive, bool trace = false>
BOTH void spectral(Pair* base, const Pair* phase, int k) {
    Pair* first = base+transpose(k);
    if constexpr (positive) {
        if (k > length/2) return;
        Pair* other = base+transpose((length-k)%length);
        Pair l[3], r[3], diff[3];
        for (int c = 0; c < 3; ++c) {
            l[c] = first[c*length];
            r[c] = other[c*length];
            diff[c] = sub<P>(l[c],conj<P>(r[c]));
            if constexpr (trace)
                diff[c] = {half_mod<P>(diff[c].x),half_mod<P>(diff[c].y)};
        }
        center<P>(l[0],l[1],l[2]);
        center<P>(r[0],r[1],r[2]);
        center<P>(diff[0],diff[1],diff[2]);
        for (int c = 0; c < 3; ++c) {
            Pair delta;
            if constexpr (trace) {
                // Adjacent odd digits advance the odd-odd product by
                // one in both the binary and the cyclic cubic indices.
                delta = add<P>(diff[c],mul<P>(diff[(c+2)%3],phase[k]));
            } else {
                delta = mul<P>(diff[c],phase[k]);
            }
            first[c*length] = sub<P>(l[c],delta);
            if (first != other) other[c*length] = sub<P>(r[c],conj<P>(delta));
        }
    } else {
        center<P>(first[0],first[length],first[2*length]);
    }
}

struct Fixture {
    std::vector<unsigned char> table = std::vector<unsigned char>(count);
    std::vector<S> digits = std::vector<S>(count);
    Fixture() {
        std::mt19937_64 random(seed);
        for (auto& v : table) v = random()&63;
        table.back() = 0;
        for (int j = 0; j < count; ++j) {
            S base = 1LL << carry_detail::width(j);
            digits[j] = S(random()&(base-1))-base/2;
        }
        S half = 1LL << (carry_detail::width(count-1)-1);
        digits.back() = initial_top < 0 ? -half : half-1;
#if defined(QUARTIC_STRESS) || defined(QUARTIC_PAIRED)
        // The first digit of every block has width 53. Force a trace
        // outside signed 64 bits without changing the balanced range.
        for (int block = 0; block < 4; ++block) {
            int j = block*sites;
#ifdef QUARTIC_PAIRED
            digits[j] = (block%2 ? 1 : -1)*(1LL << 46);
#else
            digits[j] = (block < 2 ? -1 : 1)*(1LL << 46);
#endif
            table[j] = 0;
            if (j) table[j-1] = 63;
        }
#endif
    }
};

#if defined(QUARTIC_INNER) && !defined(QUARTIC_CONFIRM)
constexpr int scales[] = {1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
#elif defined(QUARTIC_STRESS) || defined(QUARTIC_PANEL)
constexpr int scales[] = {6,1,3,1,1,6,1,1};
#elif defined(QUARTIC_CONFIRM)
constexpr int scales[] = {1,3,6,1,1,1,3,1,6,1,1,1,1,3,1,1};
#elif defined(QUARTIC_OUTER)
constexpr int scales[] = {1,3,1,1,1,1,1,1};
#else
constexpr int scales[] = {1,3,3,1};
#endif
} // namespace qgpu

#if !defined(QUARTIC_HOST_TEST) || defined(QUARTIC_SHUFFLE) || defined(QUARTIC_SIXTEEN)
#include "prime_norm_window_wheel_quarticdevicefft.cuh"
#if defined(QUARTIC_OUTER) && !defined(QUARTIC_HOST_TEST)
#include "prime_norm_window_wheel_quarticouter.cuh"
#endif
#endif

#ifdef QUARTIC_INNER
namespace qgpu {
#include "prime_norm_window_wheel_quarticinner.cuh"
#ifdef QUARTIC_SIXTEEN
#include "prime_norm_window_wheel_quarticsixteen.cuh"
#endif
#ifdef QUARTIC_SHUFFLE
#include "prime_norm_window_wheel_quarticshuffle.cuh"
#endif
}
#endif

#ifndef QUARTIC_HOST_TEST
namespace qgpu {
constexpr int tile = 16;
#ifdef QUARTIC_FOLD
constexpr const char* labels[] = {"single","fold"};
#elif defined(QUARTIC_SINGLE)
constexpr const char* labels[] = {"bridge","single"};
#elif defined(QUARTIC_TRIPLE)
constexpr const char* labels[] = {"turn","triple"};
#elif defined(QUARTIC_BRIDGE)
constexpr const char* labels[] = {"turn","bridge"};
#elif defined(QUARTIC_SIXTEEN)
constexpr const char* labels[] = {"turn","sixteen"};
#elif defined(QUARTIC_SHUFFLE)
constexpr const char* labels[] = {"turn","shuffle"};
#elif defined(QUARTIC_TURN)
constexpr const char* labels[] = {"emit","turn"};
#elif defined(QUARTIC_EMIT)
constexpr const char* labels[] = {"limb","emit"};
#elif defined(QUARTIC_LIMB)
constexpr const char* labels[] = {"control","aligned","limb"};
#elif defined(QUARTIC_INNER)
constexpr const char* labels[] = {"control","six","split","two"};
#elif defined(QUARTIC_PAIRED)
constexpr const char* labels[] = {"oddtrace","eventrace","oddfull","evenfull"};
#elif defined(QUARTIC_STRESS)
constexpr const char* labels[] = {"negative","positive","layout","trace","joint"};
#elif defined(QUARTIC_OUTER)
constexpr const char* labels[] = {"negative","positive","outer","trace","joint"};
#else
constexpr const char* labels[] = {"negative","positive","fused"};
#endif
constexpr int period = sizeof(scales)/sizeof(scales[0]);
#ifdef QUARTIC_CHAIN
static_assert(period == 16 && exponent == 83048220 && initial_top == 1);
constexpr int steps = 6*period;
#else
constexpr int steps = period;
#endif
constexpr int arms = sizeof(labels)/sizeof(labels[0]);

template<U P, bool positive>
__global__ void project_kernel(View v, const S* data, Pair* rows) {
    __shared__ Pair block[tile][tile+1];
    int x = tile*blockIdx.x, y = tile*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, plane = blockIdx.z;
    int d = (y+row)*side+x+col;
    block[row][col] = pack<P,positive>(v,data,plane/3,plane%3,d);
    __syncthreads();
    rows[plane*length+(x+row)*side+y+col] = block[col][row];
}

template<U P, bool positive>
__global__ void interpolate_kernel(View v, const Pair* rows, U* data) {
    __shared__ Pair block[4][tile][tile+1];
    int x = tile*blockIdx.x, y = tile*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, c = blockIdx.z;
    #pragma unroll
    for (int k = 0; k < 4; ++k)
        block[k][row][col] = rows[(3*k+c)*length+(x+row)*side+y+col];
    __syncthreads();
    Pair z[4];
    #pragma unroll
    for (int k = 0; k < 4; ++k) z[k] = block[k][col][row];
    unpack<P,positive>(v,z,data,c,(y+row)*side+x+col);
}

template<U P, bool inverse>
__global__ void bridge_kernel(const Pair* input, Pair* output, const Pair* middle) {
    __shared__ Pair block[tile][tile+1];
    int x = tile*blockIdx.x, y = tile*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, offset = blockIdx.z*length;
    int i = (y+row)*side+x+col;
    // omega^(x*u) is symmetric in the two matrix coordinates.
    Pair factor = middle[i];
    block[row][col] = mul<P>(input[offset+i],inverse ? conj<P>(factor) : factor);
    __syncthreads();
    output[offset+(x+row)*side+y+col] = block[col][row];
}

template<U P, bool positive, bool trace = false>
__global__ void center_kernel(Pair* rows, const Pair* phase) {
    int position = blockIdx.x*blockDim.x+threadIdx.x;
    spectral<P,positive,trace>(rows+3*length*blockIdx.y,phase,transpose(position));
}

template<U P>
__global__ __launch_bounds__(64) void fused_kernel(Pair* rows, const Pair* small) {
    __shared__ Pair scratch[side];
    Pair v[3][8];
    int offset = blockIdx.y*3*length + blockIdx.x*side + threadIdx.x;
    #pragma unroll
    for (int c = 0; c < 3; ++c) {
        #pragma unroll
        for (int j = 0; j < 8; ++j) v[c][j] = rows[offset+c*length+64*j];
        fft512<false,P>(v[c],scratch,small);
        __syncthreads();
    }
    #pragma unroll
    for (int j = 0; j < 8; ++j) center<P>(v[0][j],v[1][j],v[2][j]);
    #pragma unroll
    for (int c = 0; c < 3; ++c) {
        fft512<true,P>(v[c],scratch,small);
        __syncthreads();
        #pragma unroll
        for (int j = 0; j < 8; ++j) rows[offset+c*length+64*j] = v[c][j];
    }
}

struct Work {
    S *input, *output, *recoded;
    unsigned char* thresholds;
    Pair *a, *b;
    U *r0, *r1;
    int* state;
    void* scratch;
};

// Only diagnostic visits provide a cursor. The primary timing has
// one pair of events around the complete chain of dependent squares.
void mark(cudaEvent_t*& cursor) {
    if (cursor) check(cudaEventRecord(*cursor++));
}

template<U P, bool positive, bool adjacent = false, bool full = false>
void field(const View& v, Work work, U* result, bool fused, cudaEvent_t*& cursor) {
    dim3 threads(tile,tile), grid(side/tile,side/tile,planes);
#ifdef QUARTIC_OUTER
    const dim3 traceGrid(side/8,side/8), traceThreads(8,8,3);
    if constexpr (adjacent)
        trace_project_kernel<P,full><<<traceGrid,traceThreads>>>(v,work.recoded,work.a);
    else
#endif
        project_kernel<P,positive><<<grid,threads>>>(v,work.recoded,work.a);
    mark(cursor);
#ifdef QUARTIC_OUTER
    if (positive && fused) {
        outer<false,P>(work.a,work.b,v.small,v.middle);
    } else
#endif
    {
        rows512<false,P>(work.a,planes*side,v.small);
        bridge_kernel<P,false><<<grid,threads>>>(work.a,work.b,v.middle);
    }
    mark(cursor);
#ifndef QUARTIC_OUTER
    if (!positive && fused) {
        fused_kernel<P><<<dim3(side,4),64>>>(work.b,v.small);
    } else
#endif
    {
        rows512<false,P>(work.b,planes*side,v.small);
        center_kernel<P,positive,adjacent><<<dim3(length/128,4),128>>>(work.b,v.phase);
        rows512<true,P>(work.b,planes*side,v.small);
    }
    mark(cursor);
#ifdef QUARTIC_OUTER
    if (positive && fused) {
        outer<true,P>(work.b,work.a,v.small,v.middle);
    } else
#endif
    {
        bridge_kernel<P,true><<<grid,threads>>>(work.b,work.a,v.middle);
        rows512<true,P>(work.a,planes*side,v.small);
    }
    mark(cursor);
    grid.z = 3;
#ifdef QUARTIC_OUTER
    if constexpr (adjacent)
        trace_interpolate_kernel<P,full><<<traceGrid,traceThreads>>>(v,work.a,result);
    else
#endif
        interpolate_kernel<P,positive><<<grid,threads>>>(v,work.a,result);
    mark(cursor);
}

#ifdef QUARTIC_INNER
template<U P, int arm, bool single, bool fold, class Table>
void inner_field(const View& v, const Table* roots, Work work, U* result, cudaEvent_t*& cursor) {
    if constexpr (arm == 0) {
        field<P,true,true,true>(v,work,result,true,cursor);
        return;
    }
    const dim3 grid(side/8,side/8);
    if constexpr (arm == 1)
        trace_project_kernel<P,true><<<grid,dim3(8,8,3)>>>(v,work.recoded,work.a);
    else
        cubic_project_kernel<P,single><<<grid,dim3(8,8,4)>>>(v,work.recoded,work.a);
    mark(cursor);
    const Pair *forward = v.middle, *backward = v.middle;
#ifdef QUARTIC_SIXTEEN
    if constexpr (arm == 5) {
        forward = v.signed_middle;
        backward = v.scaled_middle;
    }
#endif
#ifdef QUARTIC_SHEARS
    if constexpr (arm == 6)
        outer<false,P,single,fold>(work.a,work.b,roots,v.bridge);
    else
#endif
        outer<false,P>(work.a,work.b,roots,forward);
    mark(cursor);
    if constexpr (arm == 1)
        inner_six<P>(work.b,roots,v.phase);
    else if constexpr (arm == 2)
        inner_split<P>(work.b,roots,v.cubic_phase);
#ifdef QUARTIC_TRIPLE
    else if constexpr (arm == 6)
        inner_two<P>(work.b,roots,v.diagonal);
#endif
#ifdef QUARTIC_SIXTEEN
    else if constexpr (arm == 5)
        sixteen_two_kernel<P><<<dim3(inner_groups,planes/3),dim3(64,2)>>>(
            work.b,roots,v.small,v.sixteen_phase);
#endif
#ifdef QUARTIC_SHUFFLE
    else if constexpr (arm == 4)
        shuffle_two_kernel<P><<<dim3(inner_groups,planes/3),dim3(64,2)>>>(
            work.b,roots,v.small,v.shuffled_phase);
#endif
    else
        inner_two<P,single,fold>(work.b,roots,v.cubic_phase);
    mark(cursor);
#ifdef QUARTIC_SHEARS
    if constexpr (arm == 6)
        outer<true,P,single,fold>(work.b,work.a,roots,v.bridge);
    else
#endif
        outer<true,P>(work.b,work.a,roots,backward);
    mark(cursor);
    if constexpr (arm == 1)
        trace_interpolate_kernel<P,true><<<grid,dim3(8,8,3)>>>(v,work.a,result);
    else
        cubic_interpolate_kernel<P,single><<<grid,dim3(8,8,4)>>>(v,work.a,result);
    mark(cursor);
}
#endif

struct Trial {
#if defined(QUARTIC_PAIRED) || defined(QUARTIC_INNER)
    View full_views[2] = {
        prepare<modulus2,true,true,true>(params2),prepare<modulus3,true,true,true>(params3)
    };
#else
    View views[4] = {
        prepare<modulus0,false>(params0),prepare<modulus1,false>(params1),
        prepare<modulus2,true>(params2),prepare<modulus3,true>(params3)
    };
#endif
#if defined(QUARTIC_OUTER) && !defined(QUARTIC_INNER)
    View trace_views[2] = {
        prepare<modulus2,true,true>(params2),prepare<modulus3,true,true>(params3)
    };
#ifdef QUARTIC_STRESS
    // Full Horner needs the ordinary tables and the adjacent phase.
    View layout_views[2] = {views[2],views[3]};
    Trial() {
        for (int k = 0; k < 2; ++k) layout_views[k].phase = trace_views[k].phase;
    }
#endif
#endif
    Fixture fixture;
    S* initial = upload(fixture.digits);
#ifdef QUARTIC_EMIT
    static constexpr int state_size = 5;
    int position = 0, limit = steps;
#else
    static constexpr int state_size = 3;
#endif
    Work work{allocate<S>(count),allocate<S>(count),allocate<S>(count),upload(fixture.table),
              allocate<Pair>(planes*length),allocate<Pair>(planes*length),
              allocate<U>(count),allocate<U>(count),allocate<int>(state_size),allocate<unsigned char>(carry_bytes)};
#ifdef QUARTIC_SINGLE
    const Work starting_buffers = work;
#endif
    void reset() {
#ifdef QUARTIC_SINGLE
        // Both timed arms start with the same digit-buffer permutation.
        work = starting_buffers;
#endif
        check(cudaMemcpy(work.input,initial,count*sizeof(S),cudaMemcpyDeviceToDevice));
        check(cudaMemset(work.state,0,state_size*sizeof(int)));
#ifdef QUARTIC_EMIT
        position = 0;
        limit = steps;
#endif
    }
#ifdef QUARTIC_INNER
    template<int arm, auto roots = &View::small, bool single = false, bool fold = false>
    void inner_fields(cudaEvent_t*& cursor) {
        inner_field<modulus2,arm,single,fold>(full_views[0],full_views[0].*roots,work,work.r0,cursor);
        inner_field<modulus3,arm,single,fold>(full_views[1],full_views[1].*roots,work,work.r1,cursor);
    }
#endif
    void step(int arm, int scale, cudaEvent_t* cursor = nullptr) {
#ifdef QUARTIC_EMIT
#ifdef QUARTIC_TURN
        constexpr bool reuse = true;
#else
        bool reuse = arm != 0;
#endif
        if (!reuse || !position) recode_digits(work.input,work.thresholds,work.recoded,work.state);
        ++position;
#else
        recode_digits(work.input,work.thresholds,work.recoded,work.state);
#endif
        mark(cursor);
#ifdef QUARTIC_INNER
        constexpr bool positive = true;
#ifdef QUARTIC_FOLD
        if (arm) inner_fields<6,&View::turn,true,true>(cursor);
        else inner_fields<6,&View::turn,true>(cursor);
#elif defined(QUARTIC_SINGLE)
        if (arm) inner_fields<6,&View::turn,true>(cursor);
        else inner_fields<6,&View::turn>(cursor);
#elif defined(QUARTIC_SHEARS)
        if (arm) inner_fields<6,&View::turn>(cursor);
        else inner_fields<3,&View::turn>(cursor);
#elif defined(QUARTIC_SIXTEEN)
        if (arm) inner_fields<5,&View::turn>(cursor);
        else inner_fields<3,&View::turn>(cursor);
#elif defined(QUARTIC_SHUFFLE)
        if (arm) inner_fields<4,&View::turn>(cursor);
        else inner_fields<3,&View::turn>(cursor);
#elif defined(QUARTIC_TURN)
        if (arm) inner_fields<3,&View::turn>(cursor);
        else inner_fields<3>(cursor);
#elif defined(QUARTIC_LIMB)
        // This comparison fixes the fastest inner algorithm on all builds.
        (void)arm;
        inner_fields<3>(cursor);
#else
        switch (arm) {
            case 0: inner_fields<0>(cursor); break;
            case 1: inner_fields<1>(cursor); break;
            case 2: inner_fields<2>(cursor); break;
            case 3: inner_fields<3>(cursor); break;
            default: throw std::runtime_error("invalid inner arm");
        }
#endif
#elif defined(QUARTIC_PAIRED)
        constexpr bool positive = true;
        if (arm < 2) {
            field<modulus2,true,true>(trace_views[0],work,work.r0,true,cursor);
            field<modulus3,true,true>(trace_views[1],work,work.r1,true,cursor);
        } else {
            field<modulus2,true,true,true>(full_views[0],work,work.r0,true,cursor);
            field<modulus3,true,true,true>(full_views[1],work,work.r1,true,cursor);
        }
#else
#ifdef QUARTIC_OUTER
        bool positive = arm != 0;
        bool fused = arm == 2 || arm == 4;
#ifdef QUARTIC_STRESS
        if (arm == 2) {
            field<modulus2,true,true,true>(layout_views[0],work,work.r0,false,cursor);
            field<modulus3,true,true,true>(layout_views[1],work,work.r1,false,cursor);
        } else
#endif
        if (arm == 3 || arm == 4) {
            field<modulus2,true,true>(trace_views[0],work,work.r0,fused,cursor);
            field<modulus3,true,true>(trace_views[1],work,work.r1,fused,cursor);
        } else
#else
        bool positive = arm == 1;
        bool fused = arm == 2;
#endif
        if (positive) {
            field<modulus2,true>(views[2],work,work.r0,fused,cursor);
            field<modulus3,true>(views[3],work,work.r1,fused,cursor);
        } else {
            field<modulus0,false>(views[0],work,work.r0,fused,cursor);
            field<modulus1,false>(views[1],work,work.r1,fused,cursor);
        }
#endif
#ifdef QUARTIC_EMIT
        if (reuse && position < limit) {
            carry_digits(work.recoded,work.r0,work.r1,modulus2,modulus3,scale,work.output,
                         work.state,work.scratch,work.thresholds,work.input);
            mark(cursor);
            std::swap(work.recoded,work.output);
            return;
        }
#endif
        carry_digits(work.recoded,work.r0,work.r1,positive ? modulus2 : modulus0,
                     positive ? modulus3 : modulus1,scale,work.output,work.state,work.scratch);
        mark(cursor);
        std::swap(work.input,work.output);
    }
    int status() const {
        int state[state_size]{};
        check(cudaMemcpy(state,work.state,sizeof(state),cudaMemcpyDeviceToHost));
#ifdef QUARTIC_EMIT
        if (state[3] || position != limit)
            throw std::runtime_error("unfinished carry or unbalanced checkpoint");
#endif
        if (state[2] || state[0] < -1 || state[0] > 1)
            throw std::runtime_error("device reported a residue or carry error");
        return state[0];
    }
    void save(int arm, int number) {
        std::string file = std::string(labels[arm])+std::to_string(number);
        int top = status();
        std::vector<S> data(count);
        check(cudaMemcpy(data.data(),work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
        auto* stream = std::fopen(file.c_str(),"wb");
        if (!stream || std::fwrite(data.data(),sizeof(S),count,stream) != count ||
            std::fwrite(&top,sizeof(int),1,stream) != 1 || std::fclose(stream))
            throw std::runtime_error("cannot write checkpoint");
    }
};

struct Clocks {
    using Device = struct nvmlDevice_st*;
    Device gpu{};
    using Read = int (*)(Device,int,unsigned*);
    Read get{};

    Clocks() {
        auto library = dlopen("libnvidia-ml.so.1",RTLD_NOW);
        if (!library) throw std::runtime_error("missing NVML");
        auto init = reinterpret_cast<int (*)()>(dlsym(library,"nvmlInit_v2"));
        auto handle = reinterpret_cast<int (*)(unsigned,Device*)>(
            dlsym(library,"nvmlDeviceGetHandleByIndex_v2"));
        get = reinterpret_cast<Read>(dlsym(library,"nvmlDeviceGetClockInfo"));
        if (!init || !handle || !get || init() || handle(0,&gpu))
            throw std::runtime_error("NVML initialization failed");
    }
    unsigned mhz(int domain) {
        unsigned v = 0;
        if (get(gpu,domain,&v) || !v) throw std::runtime_error("clock read failed");
        return v;
    }
};


template<class Kernel>
void resource(const char* name, Kernel f) {
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,f));
    std::printf("RESOURCE %s %d %zu %zu %d\n",name,attr.numRegs,attr.localSizeBytes,
                attr.sharedSizeBytes,attr.maxThreadsPerBlock);
}

#ifndef QUARTIC_PAIRED
#ifdef QUARTIC_OUTER
#ifdef QUARTIC_LIMB
// The three separately compiled arms share the order in limbmain.cu.
#elif defined(QUARTIC_INNER)
constexpr int rounds = 16;
int visit(int round, int position) {
    constexpr int first[] = {0,1,3,2};
    int slot = round/arms%2 ? arms-1-position : position;
    return (first[slot]+round)%arms;
}
#else
constexpr int rounds = 10;
int visit(int round, int position) {
    constexpr int first[] = {0,1,4,2,3};
    return (first[round < arms ? position : arms-1-position]+round)%arms;
}
#endif

void diagnose(Trial& trial, int arm) {
    // Recode once, five stages on each field, then carry once.
    constexpr int stage[] = {0,1,2,3,4,5,1,2,3,4,5,6};
    constexpr int intervals = sizeof(stage)/sizeof(stage[0]);
    cudaEvent_t events[steps*intervals+1];
    for (auto& e : events) check(cudaEventCreate(&e));
    trial.reset();
    check(cudaEventRecord(events[0]));
    for (int i = 0; i < steps; ++i)
        trial.step(arm,scales[i%period],events+1+intervals*i);
    check(cudaGetLastError());
    check(cudaEventSynchronize(events[steps*intervals]));
    double totals[7]{};
    for (int i = 0; i < steps*intervals; ++i) {
        float ms = 0;
        check(cudaEventElapsedTime(&ms,events[i],events[i+1]));
        totals[stage[i%intervals]] += ms;
    }
    std::printf("STAGES %d",arm);
    for (double ms : totals) std::printf(" %.8f",ms/steps);
    std::puts("");
    for (auto& e : events) check(cudaEventDestroy(e));
}
#else
constexpr int rounds = 12;
int visit(int round, int position) {
    constexpr int orders[][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    return orders[round < 6 ? round : 11-round][position];
}
#endif

#ifndef QUARTIC_LIMB
void run() {
    cudaDeviceProp info{};
    check(cudaGetDeviceProperties(&info,0));
    std::printf("DEVICE %s %d %d %d %d\n",info.name,info.major,info.minor,exponent,count);
#ifdef QUARTIC_INNER
    resource("row",rows512Kernel<false,modulus2>);
    resource("outer_forward",outer_kernel<false,modulus2>);
    resource("outer_inverse",outer_kernel<true,modulus2>);
    resource("layout_project",trace_project_kernel<modulus2,true>);
    resource("layout_interpolate",trace_interpolate_kernel<modulus2,true>);
    resource("trace_center",center_kernel<modulus2,true,true>);
    resource("cubic_project",cubic_project_kernel<modulus2>);
    resource("cubic_interpolate",cubic_interpolate_kernel<modulus2>);
    resource("inner_six",inner_six_kernel<modulus2>);
    resource("inner_split",inner_split_kernel<modulus2>);
    resource("inner_two",inner_two_kernel<modulus2>);
#else
    resource("row",rows512Kernel<false,modulus0>);
    resource("negative",center_kernel<modulus0,false>);
    resource("positive",center_kernel<modulus2,true>);
#ifdef QUARTIC_OUTER
    resource("outer_forward",outer_kernel<false,modulus2>);
    resource("outer_inverse",outer_kernel<true,modulus2>);
    resource("project",project_kernel<modulus2,true>);
    resource("interpolate",interpolate_kernel<modulus2,true>);
    resource("trace_project",trace_project_kernel<modulus2>);
    resource("trace_interpolate",trace_interpolate_kernel<modulus2>);
    resource("trace_center",center_kernel<modulus2,true,true>);
#ifdef QUARTIC_STRESS
    resource("layout_project",trace_project_kernel<modulus2,true>);
    resource("layout_interpolate",trace_interpolate_kernel<modulus2,true>);
#endif
#else
    resource("fused",fused_kernel<modulus0>);
#endif
#endif
    resource("lift",carry_detail::lift_kernel);
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    Trial trial;
    check(cudaDeviceSynchronize());
    std::printf("SETUP %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
    start = Clock::now();
    std::vector<S> reference(count), actual(count);
    int reference_top = 0;
    auto compare = [&]() {
        check(cudaMemcpy(actual.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
        if (trial.status() != reference_top || actual != reference)
            throw std::runtime_error("last step mismatch");
    };
    for (int arm = 0; arm < arms; ++arm) {
        trial.reset();
        for (int i = 0; i < steps; ++i) {
            trial.step(arm,scales[i]);
            check(cudaGetLastError());
            if (i < 2 || i+1 == steps) trial.save(arm,i+1);
        }
        if (!arm) {
            check(cudaMemcpy(reference.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
            reference_top = trial.status();
        }
        compare();
    }
    std::printf("CHECKS %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
    std::fflush(stdout);
    Clocks clocks;
    cudaEvent_t startEvent,stopEvent;
    check(cudaEventCreate(&startEvent));
    check(cudaEventCreate(&stopEvent));
    for (int round = 0; round < rounds; ++round) {
        for (int position = 0; position < arms; ++position) {
            int arm = visit(round,position);
            trial.reset();
            unsigned before = clocks.mhz(1);
            check(cudaEventRecord(startEvent));
            for (int scale : scales) trial.step(arm,scale);
            check(cudaEventRecord(stopEvent));
            check(cudaGetLastError());
            check(cudaEventSynchronize(stopEvent));
            float ms = 0;
            check(cudaEventElapsedTime(&ms,startEvent,stopEvent));
            std::printf("TIME %d %d %d %.8f %u %u %u\n",round,arm,steps,ms,before,clocks.mhz(1),clocks.mhz(2));
            compare();
        }
        std::fflush(stdout);
    }
    check(cudaEventDestroy(startEvent));
    check(cudaEventDestroy(stopEvent));
#ifdef QUARTIC_OUTER
    for (int arm = 0; arm < arms; ++arm) {
        diagnose(trial,arm);
        compare();
    }
#endif
    std::puts("DONE");
}
#endif
#endif
} // namespace qgpu

#else
// Host replay of all field arithmetic and index maps, with scalar row DFTs
// implemented by a different radix and the established CPU reconstruction.
namespace qgpu {
template<U P>
void host_rows(std::vector<Pair>& plane, const Pair* roots, bool inverse) {
    for (int offset = 0; offset < planes*length; offset += side) {
        Pair* row = plane.data()+offset;
        int reversed = 0;
        for (int j = 1; j < side; ++j) {
            int bit = side/2;
            while (reversed&bit) { reversed ^= bit; bit /= 2; }
            reversed ^= bit;
            if (j < reversed) std::swap(row[j],row[reversed]);
        }
        for (int step = 1; step < side; step *= 2) {
            for (int i = 0; i < side; i += 2*step) {
                for (int j = 0; j < step; ++j) {
                    Pair r = roots[j*side/(2*step)];
                    Pair a = row[i+j], b = mul<P>(row[i+j+step],inverse ? conj<P>(r) : r);
                    row[i+j] = add<P>(a,b);
                    row[i+j+step] = sub<P>(a,b);
                }
            }
        }
    }
}

#ifdef QUARTIC_INNER
template<U P, bool inverse>
void host_cubic(std::vector<Pair>& plane, U gamma) {
    for (int i = 0; i < planes; i += 3) {
        for (int d = 0; d < length; ++d) {
            Pair* first = plane.data()+i*length+d;
            Pair z[] = {first[0],first[length],first[2*length]};
            cubic_dft<P,inverse>(z,gamma);
            for (int h = 0; h < 3; ++h) first[h*length] = z[h];
        }
    }
}

// Separate input and output preserve both copies of self-paired rows in
// the fused launches. A visit counter also checks the split launch's skips.
template<U P>
void host_inner(const View& view, int arm, const Pair* src, Pair* dst) {
    std::vector<unsigned char> writes(3*length);
    auto store = [&](int index, Pair value) {
        if (writes.at(index)++) throw std::runtime_error("duplicate inner write");
        dst[index] = value;
    };
    int groups = arm == 1 ? inner_binary_groups : inner_groups;
    for (int g = 0; g < groups; ++g) {
        int row = inner_row(g), opposite = inner_opposite(row);
        if (inner_opposite(opposite) != row) throw std::runtime_error("bad inner row");
        for (int x = 0; x < side; ++x) {
            int mate = inner_partner(row%side,x);
            if (inner_partner(opposite%side,mate) != x) throw std::runtime_error("bad inner slot");
            int i = row*side+x, j = opposite*side+mate;
            if (arm == 1) {
                Pair l[3], r[3];
                for (int c = 0; c < 3; ++c) {
                    l[c] = src[i+c*length];
                    r[c] = src[j+c*length];
                }
                inner_six_pair<P>(l,r,view.phase[transpose(i)]);
                for (int c = 0; c < 3; ++c) {
                    store(i+c*length,l[c]);
                    if (row != opposite) store(j+c*length,r[c]);
                }
            } else {
                if (arm == 2 && row == opposite && x > mate) continue;
                Pair l = src[i], r = src[j];
                inner_diag_pair<P>(l,r,view.cubic_phase[i]);
                store(i,l);
                if (arm == 2 ? i != j : row != opposite) store(j,r);
            }
        }
    }
    if (std::find(writes.begin(),writes.end(),0) != writes.end())
        throw std::runtime_error("missing inner write");
}
#endif

template<U P, bool positive, bool adjacent = false, bool full = false>
void host_field(const Parameters& params, const std::vector<S>& data, std::vector<U>& result,
                [[maybe_unused]] int arm = 0) {
    View view = prepare<P,positive,adjacent,full>(params);
    std::vector<Pair> a(planes*length), b(planes*length);
#ifdef QUARTIC_OUTER
    if constexpr (adjacent) {
        for (int j = 0; j < 3*length; ++j) {
            Pair z[4];
            trace_pack<P,full>(view,data.data(),z,j);
            for (int k = 0; k < 4; ++k)
                a[(3*k+j%3)*length+transpose(j%length)] = z[k];
        }
    } else
#endif
    {
        for (int i = 0; i < planes; ++i)
            for (int d = 0; d < length; ++d)
                a[i*length+transpose(d)] = pack<P,positive>(view,data.data(),i/3,i%3,d);
    }
#ifdef QUARTIC_INNER
    if (arm >= 2) host_cubic<P,false>(a,view.gamma);
#endif
    host_rows<P>(a,view.small,false);
    for (int i = 0; i < planes; ++i)
        for (int d = 0; d < length; ++d)
            b[i*length+transpose(d)] = mul<P>(a[i*length+d],view.middle[d]);
    host_rows<P>(b,view.small,false);
#ifdef QUARTIC_INNER
    if (arm) {
        for (int offset = 0; offset < planes*length; offset += 3*length)
            host_inner<P>(view,arm,b.data()+offset,a.data()+offset);
        a.swap(b);
    } else
#endif
    {
        for (int root = 0; root < 4; ++root)
            for (int k = 0; k < length; ++k)
                spectral<P,positive,adjacent>(b.data()+root*3*length,view.phase,k);
    }
    host_rows<P>(b,view.small,true);
    for (int i = 0; i < planes; ++i)
        for (int d = 0; d < length; ++d)
            a[i*length+transpose(d)] = mul<P>(b[i*length+d],conj<P>(view.middle[d]));
    host_rows<P>(a,view.small,true);
#ifdef QUARTIC_INNER
    if (arm >= 2) host_cubic<P,true>(a,view.gamma);
    delete[] view.cubic_phase;
#ifdef QUARTIC_SHEARS
    delete[] view.bridge;
#endif
#ifdef QUARTIC_TRIPLE
    delete[] view.diagonal;
#endif
#ifdef QUARTIC_SIXTEEN
    delete[] view.signed_middle;
    delete[] view.scaled_middle;
    delete[] view.sixteen_phase;
#endif
#ifdef QUARTIC_SHUFFLE
    delete[] view.shuffled_phase;
#endif
#endif
    for (int c = 0; c < 3; ++c) {
        for (int d = 0; d < length; ++d) {
            Pair z[4];
            for (int k = 0; k < 4; ++k) z[k] = a[(k*3+c)*length+transpose(d)];
#ifdef QUARTIC_OUTER
            if constexpr (adjacent)
                trace_unpack<P,full>(view,z,result.data(),d+((c+3-d%3)%3)*length);
            else
#endif
                unpack<P,positive>(view,z,result.data(),c,d);
        }
    }
    delete[] view.entry;
    delete[] view.exit;
    delete[] view.small;
#ifdef QUARTIC_TURN
    delete[] view.turn;
#endif
    delete[] view.middle;
    delete[] view.phase;
}

void run() {
    Fixture test;
    std::vector<S> data(count), output(count);
    std::vector<U> r0(count), r1(count);
    int top = 0;
    for (int j = 0; j < count; ++j)
        top = carry_detail::recode_one(test.digits.data(),test.table.data(),data.data(),j);
    if (top != initial_top) throw std::runtime_error("unexpected initial top carry");
#ifdef QUARTIC_INNER
    constexpr int host_paths = 4;
#elif defined(QUARTIC_PANEL)
    constexpr int host_paths = 4;
    std::vector<S> reference;
    int reference_trit = 0;
#ifdef QUARTIC_PAIRED
    constexpr S magnitude = 127LL << 46;
    for (int block = 0; block < 4; ++block)
        if (data[block*sites] != (block%2 ? -magnitude : magnitude))
            throw std::runtime_error("missing alternating trace");
    static_assert(__int128(magnitude)*(7-5*carry_detail::quartic_v) > INT64_MAX);
#endif
#elif defined(QUARTIC_STRESS)
    constexpr int host_paths = 4;
    constexpr S magnitude = 127LL << 46;
    for (int block = 0; block < 4; ++block)
        if (data[block*sites] != (block < 2 ? magnitude : -magnitude))
            throw std::runtime_error("missing extreme trace");
    static_assert(__int128(magnitude)*1198 > INT64_MAX);
#elif defined(QUARTIC_OUTER)
    constexpr int host_paths = 3;
#else
    constexpr int host_paths = 2;
#endif
#ifdef QUARTIC_LIMB
    constexpr int first_path = 3;
#else
    constexpr int first_path = 0;
#endif
    for (int path = first_path; path < host_paths; ++path) {
#ifdef QUARTIC_INNER
        constexpr bool positive = true;
        host_field<modulus2,true,true,true>(params2,data,r0,path);
        host_field<modulus3,true,true,true>(params3,data,r1,path);
#else
        int positive = path;
#if defined(QUARTIC_STRESS) || defined(QUARTIC_PANEL)
        if (positive == 3) {
            host_field<modulus2,true,true,true>(params2,data,r0);
            host_field<modulus3,true,true,true>(params3,data,r1);
        } else
#endif
#ifdef QUARTIC_OUTER
        if (positive == 2) {
            host_field<modulus2,true,true>(params2,data,r0);
            host_field<modulus3,true,true>(params3,data,r1);
        } else
#endif
        if (positive) {
            host_field<modulus2,true>(params2,data,r0);
            host_field<modulus3,true>(params3,data,r1);
        } else {
            host_field<modulus0,false>(params0,data,r0);
            host_field<modulus1,false>(params1,data,r1);
        }
#endif
        int h = finish_square(data,top,r0,r1,positive ? modulus2 : modulus0,
                              positive ? modulus3 : modulus1,exponent,carry_detail::quartic_t,
                              carry_detail::quartic_v,scales[0],output);
#ifdef QUARTIC_PANEL
        carry_detail::check_warps(data,top,r0,r1,positive ? modulus2 : modulus0,
                                  positive ? modulus3 : modulus1,scales[0],output,h);
        if (!positive) {
            if (!verify_square(test.digits,0,output,h,exponent,carry_detail::quartic_t,
                               carry_detail::quartic_v,scales[0]))
                throw std::runtime_error("panel GMP mismatch");
            reference = output;
            reference_trit = h;
        } else if (h != reference_trit || output != reference) {
            throw std::runtime_error("panel path mismatch");
        }
        std::printf("PASS %d %d %d %d %d\n",positive,exponent,carry_detail::quartic_t,
                    carry_detail::quartic_v,h);
#else
        if (std::fwrite(output.data(),sizeof(S),count,stdout) != count ||
            std::fwrite(&h,sizeof(h),1,stdout) != 1) throw std::runtime_error("host output");
#endif
    }
}
} // namespace qgpu
#endif

#if (!defined(QUARTIC_PAIRED) && !defined(QUARTIC_LIMB)) || defined(QUARTIC_HOST_TEST)
int main() {
    try {
        qgpu::run();
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"Quartic test failed: %s\n",error.what());
        return 1;
    }
}
#endif
