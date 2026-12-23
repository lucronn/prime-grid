// Full 2^21-coefficient transform replay. Each transpose stands for
// the two sides of a CUDA block barrier. Test every field separately.
#include "gfn_family_shared_backend.cuh"
#include "wide_columns.h"
#include "gfn_discovery_ordinary_ntt.cuh"
#include <algorithm>
#include <cassert>
#include <ctime>
#include <cstdio>
#include <memory>
#include <gmpxx.h>

namespace {
using namespace shared_wide;
using Data = std::vector<U>;
using Table = ordinary_ntt::detail::Roots<ntt::size>;
constexpr int n = ntt::size;
using Row = std::array<Lane,256>;

void forward(Row& x, const U* plane, U q, const uint2* roots, int row) {
    for (int lane = 0; lane < 256; ++lane) {
        for (int i = 0; i < 16; ++i) x[lane][i] = plane[256*i+lane];
        op::run<false,false,4,512>(x[lane].data(),q,roots,row);
    }
    transpose<256,16>(x);
    for (int lane = 0; lane < 256; ++lane)
        op::run<false,false,4,8192>(x[lane].data(),q,roots,16*row+lane/16);
    transpose<16,1>(x);
    for (int lane = 0; lane < 256; ++lane)
        op::run<false,false,3,131072>(x[lane].data(),q,roots,256*row+lane);
}

void packed(Data& left, Data* right, const uint2* roots) {
    const U q = roots[0].x;
    columns<false,false>(left.data(),roots);
    if (right) columns<false,false>(right->data(),roots);
    for (int block = 0; block < 512; ++block) {
        const int physical = op::paired_row(block);
        const int row = op::row_start(physical);
        U* line = left.data()+4096*physical;
        Row x, y;
        forward(x,line,q,roots,row);
        if (right) forward(y,right->data()+4096*physical,q,roots,row);
        for (int lane = 0; lane < 256; ++lane) {
            const int start = row*256+lane;
            auto words = x[lane].data();
            if (right) product_fold(words,y[lane].data(),q,roots,start);
            else op::fold<false>(words,q,roots,start);
            op::run<false,true,3,131072>(words,q,roots,start);
        }
        transpose<1,16>(x);
        for (int lane = 0; lane < 256; ++lane)
            op::run<false,true,4,8192>(x[lane].data(),q,roots,row*16+lane/16);
        transpose<16,256>(x);
        for (int lane = 0; lane < 256; ++lane) {
            op::run<false,true,4,512>(x[lane].data(),q,roots,row);
            for (int i = 0; i < 16; ++i) line[256*i+lane] = x[lane][i];
        }
    }
    columns<false,true>(left.data(),roots);
}

void reference(Data& left, Data* right, const Table& table) {
    auto transform = [&](Data& a) {
        for (int j = 0; j < n/2; ++j) table.twist<false>(a.data(),j);
        for (int h = n/2; h; h /= 2)
            for (int j = 0; j < n/2; ++j) table.butterfly<false>(a.data(),h,j);
    };
    transform(left);
    if (right) transform(*right);
    for (int j = 0; j < n; ++j) {
        if (right) left[j] = U(W(left[j])*(*right)[j]%table.q);
        else table.square_value(left[j]);
    }
    for (int h = 1; h < n; h *= 2)
        for (int j = 0; j < n/2; ++j) table.butterfly<true>(left.data(),h,j);
    for (int j = 0; j < n/2; ++j) table.twist<true>(left.data(),j);
}

void edges(const uint2* roots) {
    const U q = roots[0].x;
    U x[16], y[16];
    for (U a : {0u,1u,q-1,2*q-1,4*q-1}) {
        for (U b : {0u,1u,q-1,2*q-1,4*q-1}) {
            std::fill_n(x,16,a);
            std::fill_n(y,16,b);
            product_fold(x,y,q,roots,131072);
            const U inverse = op::power((1ULL<<32)%q,q-2,q);
            const W both = W(a)*b%q*inverse%q;
            for (int k = 0; k < 8; ++k) {
                const U weight = roots[131072*(4+k/2)].x;
                const U w = k&1 ? q-weight : weight;
                assert(x[2*k] < 2*q && x[2*k]%q == both*(w+1)%q);
                assert(x[2*k+1] < 2*q && x[2*k+1]%q == 2*both%q);
            }
        }
    }
}
void benchmark() {
    const auto roots = ntt::roots();
    auto independent = std::make_unique<Table>();
    std::mt19937 rng(202612234u);
    Data a(n), b(n);
    for (int field = 0; field < 12; ++field) {
        const auto* w = roots.data()+field*ntt::length;
        const U q = ordinary_constants::primes[field];
        assert(q == w[0].x && q < (1u<<30));
        independent->prepare(q);
        edges(w);
        for (int j = 0; j < n; ++j) {
            a[j] = j%64 ? rng()%q : 0;
            b[j] = j%32 ? rng()%q : q-1;
        }
        a[0] = b[n-1] = a[n-2] = q-1;
        b[0] = a[n-1] = b[n-2] = 1;
        for (int product : {0,1}) {
            Data fast_result = a, control = a, temp = b;
            double elapsed[2]{};
            for (int pass : {0,1}) {
                temp = b;
                const int fast_pass = (field+product+pass)%2;
                const auto tick = std::clock();
                if (fast_pass) packed(fast_result,product ? &temp : nullptr,w);
                else reference(control,product ? &temp : nullptr,*independent);
                elapsed[fast_pass] = double(std::clock()-tick)/CLOCKS_PER_SEC;
            }
            for (int j = 0; j < n; ++j) {
                assert(fast_result[j] < q);
                assert(W(fast_result[j])*4096%q == control[j]);
            }
            std::printf("%d %d %.6f %.6f\n",field,product,elapsed[0],elapsed[1]);
        }
    }
}

using Big = mpz_class;

// A dense constant polynomial with one exceptional coefficient.
struct Operand {
    Big value, change;
    int index;

    void fill(Data& plane, U q) const {
        const Big exception = value+change;
        std::fill(plane.begin(), plane.end(), mpz_fdiv_ui(value.get_mpz_t(),q));
        plane[index] = mpz_fdiv_ui(exception.get_mpz_t(),q);
    }
};

Data transform(const Operand& a, const Operand& b) {
    const auto roots = ntt::roots();
    Data raw(12*n), x(n), y(n);
    for (int field = 0; field < 12; ++field) {
        const auto* w = roots.data()+field*ntt::length;
        const U q = ordinary_constants::primes[field];
        a.fill(x,q);
        if (&a != &b) b.fill(y,q);
        packed(x,&a != &b ? &y : nullptr,w);
        std::copy(x.begin(),x.end(),raw.begin()+field*n);
    }
    return raw;
}

Big signed_limbs(const I* tile, int slot, int column) {
    Big value;
    for (int k = crt::limbs-1; k >= 0; --k)
        value = (value << 27)+long(tile[(column*crt::limbs+k)*pitch+slot]);
    return value;
}

void connected(const Operand& a, const Operand& b, U factor, const Big& base) {
    const auto raw = transform(a,b);
    Data output(12*n);
    const Big ab = a.value*b.value;
    const Big dx = a.change*b.value, dy = a.value*b.change;
    const Big cross = a.change*b.change;
    const int index = a.index+b.index;
    assert(index >= n);
    std::array<I,crt::stride*pitch> tile;
    std::array<Big,pitch> low, middle;
    std::array<long,pitch> high;
    Big predicted, digit;
    for (int start = 0; start < n; start += lanes) {
        for (int slot = 0; slot < pitch; ++slot) {
            const int pos = (start+slot+n-2)%n;
            split(raw.data(),n,pos,factor,tile.data(),slot);
            low[slot] = signed_limbs(tile.data(),slot,0);
            middle[slot] = signed_limbs(tile.data(),slot,1);
            high[slot] = long(tile[2*crt::limbs*pitch+slot]);
            // Of N pairs exactly pos+1 do not wrap. Each exceptional
            // entry changes one pair and the two changes cross once.
            predicted = (2*(pos+1)-n)*ab;
            predicted += (pos < a.index ? -1 : 1)*dx;
            predicted += (pos < b.index ? -1 : 1)*dy;
            if (pos == index-n) predicted -= cross;
            for (int j = 0; j < 12; ++j) {
                const U q = ordinary_constants::primes[j];
                const U word = raw[j*n+pos];
                assert(word < q && W(word)*4096%q == mpz_fdiv_ui(predicted.get_mpz_t(),q));
            }
            assert(low[slot]+base*(middle[slot]+base*high[slot]) == predicted*factor);
        }
        for (int lane = 0; lane < lanes; ++lane) {
            const int pos = start+lane;
            join(tile.data(),lane,output.data(),n,pos);
            digit = low[lane+2]+(pos == 0 ? -1 : 1)*middle[lane+1]
                    +(pos < 2 ? -1 : 1)*high[lane];
            assert(2*abs(digit) <= 3*base);
            for (int j = 0; j < 12; ++j)
                assert(output[j*n+pos] == mpz_fdiv_ui(digit.get_mpz_t(),ordinary_constants::primes[j]));
        }
    }
    std::printf("multiplier %u, coefficients %d, raw and joined words %d\n",factor,n,24*n);
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 1) {
        benchmark();
        return 0;
    }
    assert(argc == 2 && std::string(argv[1]) == "--connected");
    const Big base(ordinary_constants::radix);
    const Big limit = 3*base/2;
    const Operand a{limit-1,1-2*limit,n-1};
    const Operand b{11-limit,2*limit-14,1};
    connected(a,a,3,base);
    connected(a,b,1,base);
}
