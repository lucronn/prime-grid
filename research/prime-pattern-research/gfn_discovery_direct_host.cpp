// Serial replay of the two cooperative carry phases. The host builder
// inserts a return at the named barrier and substitutes a smaller grid.
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdint>

struct { unsigned x; } threadIdx;
static int channel[512][6];
static bool bootstrap, omit_low;
static int component;

static void __syncwarp(unsigned mask) {
    assert(mask==0xffffffffu);
}

static int __shfl_sync(unsigned mask, int word, int source) {
    const int lane = int(threadIdx.x)-512;
    assert(mask==0xffffffffu);
    assert(source==(bootstrap ? lane^1 : (lane+31)%32));
    const int j = component++;
    assert(j<(bootstrap ? 6 : 1));
    const int other = lane/32*32+source;
    if (!bootstrap && lane%32==31) assert(channel[lane][0]==word);
    channel[lane][j] = word;
    return channel[other][j];
}

#include <gfn_discovery_direct_ring.cuh>

namespace {
using namespace ring;
using Image = std::array<U,fields*length>;
using Draws = std::array<uint16_t,length>;
constexpr int groups = rows/warps;
static_assert(groups==2 && tiles==4 && sizeof(CarryStorage)==12736);

struct CarryGroup {
    CarryStorage state{};
    S edges[threads]{};

    template<int A>
    void seed_group(const Image& data, const Draws& draws, int g, int fault) {
        bootstrap = true;
        for (int lane=0; lane<threads; ++lane) {
            component = 0;
            threadIdx.x = threads+lane;
            initialize<A>(data.data(),draws.data(),state,g*warps,edges[lane]);
            assert(component==(lane<32 ? 6 : 0));
        }
        if (!g && fault==1) {
            const Four a = state.first[0];
            const Two b = state.last[0];
            state.first[0] = {-a.a,-a.b,-a.c,-a.d};
            state.last[0] = {-b.e,-b.f};
        }
        if (!g && fault==2) state.seed[0] = -state.seed[0];
        for (int lane=0; lane<threads; ++lane)
            edges[lane] = initial_edge(state,lane);
    }

    template<int A>
    void step(Image& data, const Draws& draws, int g, int t) {
        bootstrap = false;
        // Materialize all writes before the first warp read. Each lane
        // then repeats its own identical store in the unmodified step.
        for (int lane=0; lane<threads; ++lane) {
            const int warp = lane/width, c = lane%width;
            const U* src = data.data()+t*fields*plane+g*threads+lane;
            const auto first = direct::recover<A>(src,plane);
            put(state,33*warp+((t%2) ? 31-c : c+1),first.sent);
            if (c==31) channel[lane][0] = edges[lane];
        }
        for (int lane=0; lane<threads; ++lane) {
            component = 0;
            threadIdx.x = threads+lane;
            advance<A>(data.data(),draws.data(),state,g*warps,t,edges[lane]);
            assert(component==1);
        }
    }
};

template<int A>
void execute(const Image& original, const Draws& draws, int fault, Image& data) {
    data = original;
    omit_low = fault==3;
    CarryGroup states[groups];
    for (int g=0; g<groups; ++g) states[g].seed_group<A>(data,draws,g,fault);
    for (int t=0; t<tiles; ++t)
        for (int g=0; g<groups; ++g) states[g].step<A>(data,draws,g,t);
}

template<int A>
void replay() {
    Image original, data, expected;
    Draws draws;
    assert(fread(original.data(),sizeof(U),original.size(),stdin)==original.size());
    assert(fread(draws.data(),sizeof(uint16_t),length,stdin)==length);
    execute<A>(original,draws,0,expected);
    assert(fwrite(expected.data(),sizeof(U),expected.size(),stdout)==expected.size());
    for (int fault=1; fault<=3; ++fault) {
        execute<A>(original,draws,fault,data);
        int differences = 0;
        for (size_t i=0; i<data.size(); ++i) differences += data[i]!=expected[i];
        assert(differences);
        assert(fwrite(&differences,sizeof(int),1,stdout)==1);
    }
}
} // namespace

int main() {
    replay<1>();
    replay<3>();
    assert(getchar()==EOF);
}
