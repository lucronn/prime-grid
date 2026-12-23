// Run the generated carry lanes at physical IDs 512..1023. The upper half
// of each block owns its own Storage, separate from the column scratch.
#include <warp.h>
#include <bitset>

std::bitset<512> arrivals;
std::suspend_always named_barrier() {
    const uint32_t lane = threadIdx.x-512u;
    assert(lane<512 && !arrivals.test(lane));
    arrivals.set(lane);
    return {};
}

#include <row_lanes.h>

namespace {
using namespace ring;
namespace dc = dither_carry;
static_assert(threads==512 && block_threads==1024 && carry_blocks==32);

S& edge(CarryStorage& storage, int warp) {
#if SCALED
    return storage.edge[warp];
#else
    return storage.hi[width+warp];
#endif
}

struct Image {
    std::vector<U> work = std::vector<U>(fields*length);
    std::vector<uint16_t> draws = std::vector<uint16_t>(length);
    std::vector<uint8_t> parity = std::vector<uint8_t>(length);
    std::vector<uint8_t> next = std::vector<uint8_t>(length,255);
    std::vector<uint8_t> expected_bits = std::vector<uint8_t>(length);
    std::array<U,fields*width> expected;
};

// Advance in ordinary logical order, retaining both predecessor values.
// The two initial halo positions are read directly from the full image.
struct Reference {
#if SCALED
    Residues projection{};
    S correction = 0;
#else
    Slope slope{};
    Quotient prior{};
#endif

    template<int A>
    void step(Image& image, int i, int col) {
        Lift x;
        const auto* words = image.work.data();
        const auto* bits = image.parity.data();
#if SCALED
        dc::lift_at<false,A>(words,bits,length,i,x,i);
        const S h = dc::correction<false,A>(x,projection,i,image.draws[i]);
        if (col >= 0)
            dc::emit_at<false,A>(x,h,correction,image.expected.data(),image.expected_bits.data(),
                                 width,i,col);
        projection = x.current;
        correction = h;
#else
        const Slope current = dc::lift<false,A>(words,bits,length,i,x);
        const auto z = dc::quotient<false,A>(x,slope,i,image.draws[i]);
        if (col >= 0)
            dc::emit_at<A>(x,z,prior,image.expected.data(),image.expected_bits.data(),width,i,col);
        slope = current;
        prior = z;
#endif
    }

    void verify(CarryStorage& shared, int warp, int tile) const {
        const int slot = 33*warp+width*(tile%2);
#if SCALED
        assert(edge(shared,warp)==correction && shared.bits[slot]==projection.parity);
        for (int j=0; j<5; ++j) assert(shared.words[j][slot]==projection.p[j]);
#else
        assert(edge(shared,warp)==slope.hi && shared.bits[slot]==prior.parity);
        for (int j=0; j<fields; ++j) assert(shared.words[j][slot]==prior.z[j]);
#endif
    }
};

template<int A>
void bootstrap(Image& image, CarryStorage& shared, int first) {
    arrivals.reset();
    std::array<Lane,threads> lanes;
    for (int i=threads-1; i>=0; --i) {
        threadIdx.x = threads+i;
        lanes[i] = initialize<A>(image.work.data(),image.draws.data(),shared,first,image.parity.data());
    }
    // Only the first physical warp of the upper half is at the warp barrier.
    assert(arrivals.count()==threads-width);
    for (int i=0; i<width; ++i) {
        assert(!arrivals.test(i));
        threadIdx.x = threads+i;
        lanes[i].frame.resume();
    }
    assert(arrivals.all());
    for (int i=0; i<threads; ++i) {
        threadIdx.x = threads+i;
        lanes[i].finish();
    }
}

enum class Fault { clean, edge, word, parity };

template<int A>
void simulate(Image& image, CarryStorage& shared, U* current, int first,
              int warp, int tile, Fault fault) {
    const int row = first+warp;
    const int base = row*pitch+tile*width;
    const int local = row*width;
    const int incoming = 33*warp+(tile%2)*width;
    if (fault==Fault::edge) edge(shared,warp) ^= SCALED ? 1 : (1<<29);
    if (fault==Fault::word) shared.words[0][incoming] ^= 1;
    if (fault==Fault::parity) shared.bits[incoming] ^= 1;
    std::array<Lane,width> lanes;
    for (int col=0; col<width; ++col) {
        image.next[base+col] = 255;
        for (int j=0; j<fields; ++j)
            current[j*plane+local+col] = tile==tiles-1 ? 0u : image.work[j*length+base+col];
        threadIdx.x = threads+warp*width+col;
        lanes[col] = advance<A>(image.work.data(),current,image.draws.data(),shared,
                                first,tile,image.parity.data(),image.next.data());
    }
    // Both layouts have one warp barrier and one shuffle, in opposite orders.
    for (int col=width-1; col>=0; --col) {
        threadIdx.x = threads+warp*width+col;
        lanes[col].frame.resume();
    }
    for (int col=0; col<width; ++col) {
        threadIdx.x = threads+warp*width+col;
        lanes[col].finish();
    }
    int word_errors=0, bit_errors=0;
    for (int col=0; col<width; ++col) {
        bit_errors += image.next[base+col]!=image.expected_bits[base+col];
        for (int j=0; j<fields; ++j)
            word_errors += current[j*plane+local+col]!=image.expected[j*width+col];
    }
    if (fault==Fault::clean) {
        assert(!word_errors && !bit_errors);
    } else if (fault==Fault::edge) {
        assert(word_errors>0);
        if (SCALED) assert(word_errors==fields && bit_errors==1);
    } else if (fault==Fault::word) {
        assert(word_errors>0);
        if (!SCALED) assert(word_errors==1 && !bit_errors);
    } else {
        assert(bit_errors>=1);
        if (!SCALED) assert(!word_errors && bit_errors==1);
    }
}

template<int A>
void check() {
    Image image;
    constexpr auto plan = dc::parameters<A>();
    std::mt19937 random(2026122137u+A);
    for (int i=0; i<length; ++i) {
        image.parity[i] = uint8_t(random()>>31);
        image.draws[i] = uint16_t((random()&65532u)|2u);
    }
    for (int j=0; j<fields; ++j) {
        const U bound = 3u*plan.q[j]/4;
        for (int i=0; i<length; ++i) {
            U word = U(random()%(2*bound+1))-bound;
            if ((i&255)==0) word = bound;
            if ((i&255)==255) word = 0u-bound;
            image.work[j*length+i] = word;
        }
    }
    int checked=0, damaged=0, edges=0;
    std::vector<U> scratch(scratch_words);
    for (int first=0; first<rows; first+=warps) {
        CarryStorage storage{};
        bootstrap<A>(image,storage,first);
        std::array<Reference,warps> history{};
        for (int warp=0; warp<warps; ++warp) {
            for (int offset : {-2,-1})
                history[warp].step<A>(image,((first+warp)*pitch+offset+length)%length,-1);
            history[warp].verify(storage,warp,0);
            ++edges;
        }
        for (int tile=0; tile<tiles; ++tile) {
            auto* current = scratch.data()+(tile%slots)*fields*plane;
            for (int k=0; k<warps; ++k) {
                const int warp = (tile&1) ? k : warps-1-k;
                const int base = (first+warp)*pitch+tile*width;
                for (int col=0; col<width; ++col)
                    history[warp].step<A>(image,base+col,col);
                if ((tile<2 || tile>=tiles-2) && (warp==0 || warp==warps-1)) {
                    for (Fault fault : {Fault::edge,Fault::word,Fault::parity}) {
                        auto copy = storage;
                        simulate<A>(image,copy,current,first,warp,tile,fault);
                        ++damaged;
                    }
                }
                simulate<A>(image,storage,current,first,warp,tile,Fault::clean);
                history[warp].verify(storage,warp,tile+1);
                ++edges;
                checked += width;
            }
        }
    }
    assert(checked==length && damaged==24*carry_blocks && edges==rows*(tiles+1));
    std::printf("x%d matched %d words, %d parities, %d edge states, %d damaged seams\n",
                A,fields*checked,checked,edges,damaged);
}
} // namespace

int main() {
    check<1>();
    check<3>();
}
