// Host execution of the candidate and generated K, including the middle square.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <gfn_discovery_direct_carry.cuh>
#include "gfn_discovery_byte_fan.cuh"

#ifdef NDEBUG
#error Enable validation assertions.
#endif

namespace direct {
constexpr Plan shifted(Plan plan) {
    for (int i=0; i<11; ++i) {
        auto& row = plan.output[i];
        row.cross = I(W(row.cross)-((2*W(plan.q[i]))<<32));
    }
    return plan;
}
template<> constexpr Plan parameters<11>() { return shifted(parameters<1>()); }
template<> constexpr Plan parameters<13>() { return shifted(parameters<3>()); }
} // namespace direct

namespace {
using namespace fan;
using I = int64_t;
constexpr int plane = 512*32;
constexpr int full = folded_transform::size;
using Image = std::vector<U>;
std::mt19937 rng(20261223);
int carry_words = 0, inverse_words = 0, edge_words = 0, ties = 0;

template<int A>
void check_carry() {
    constexpr auto plan = direct::parameters<A>();
    std::mt19937 samples(20261223);
    for (int i=0; i<64; ++i) {
        auto sample = [&](S radius) {
            if (i<2) return i ? radius : -radius;
            return S(samples()%U(2*radius+1))-radius;
        };
        direct::Projection x{};
        for (int j=0; j<6; ++j) x.terms[j] = sample(plan.q[5+j]/2);
        x.terms[6] = sample(13);
        x.terms[7] = i&1;
        x.h = sample(10800829);
        for (int j=0; j<6; j+=2) x.common += direct::W(I(x.terms[j])*x.terms[j+1]);
        const S previous = sample(10800829);
        auto y = x;
        U original[11], shifted[11];
        const auto bit = direct::emit<A>(x,previous,original,1);
        assert(bit==direct::emit<A+10>(y,previous,shifted,1));
        assert(bit==((i^previous)&1));
        for (int j=0; j<11; ++j) {
            const I word = S(original[j]);
            assert(std::abs(word)<plan.q[j] && word+2*I(plan.q[j])==shifted[j]);
            ++carry_words;
        }
    }
}

struct Case {
    S q,limit,pad;
    Panel panel;
};

Case load_panel() {
    Case job{};
    U unit;
    auto& panel = job.panel;
    std::cin >> job.q >> unit >> panel.shift >> job.limit >> job.pad;
    assert(std::cin && panel.shift%job.q==0);
    panel.unit = parity_oriented::encode(unit,job.q);
    for (int k=0; k<6; ++k)
        for (int lane=0; lane<32; ++lane) {
            U word = 0;
            for (int j=0; j<4; ++j) {
                int value;
                std::cin >> value;
                assert(std::cin && -128<=value && value<=127);
                word |= (U(value)&255)<<(8*j);
            }
            if (k<4) panel.head[lane].word[k] = word;
            else panel.tail[lane].word[k-4] = word;
        }
    return job;
}

template<bool Inverse>
void roots_for(Panel& panel, const Compact& bank) {
    for (int t=0; t<4; ++t)
        for (int side=0; side<2; ++side) {
            const int i = Inverse ? t+4*side : 2*t+side;
            const int first = 2+i/4;
            const auto parent = layer_roots<Inverse,2,2>(&bank,first);
            const auto child = layer_roots<Inverse,2,3>(&bank,first);
            auto& twin = panel.first[t];
            Root w = parent.group[i%4];
            if (t&1) w = {-w.value,-w.quotient};
            (side ? twin.b : twin.a) = w;
            panel.last[side][t] = {child.group[2*(i%4)],child.group[2*(i%4)+1]};
        }
}

// Compare both layers before byte extraction. Widen the K side before adding
// the bias so comparison with the unsigned word also detects wraparound.
void check_inverse(const Frame* group, Quad* scratch, int lane, const Compact* bank, const Case& job) {
    Frame raw[4];
    for (int t=0; t<4; ++t) transfer<true>(raw[t],scratch,lane+t);
    for (int side=0; side<2; ++side)
        for (int bit=0; bit<2; ++bit) {
            S words[16];
            for (int i=0; i<16; ++i) words[i] = raw[i/4].x[side][i%4][bit];
            ColumnWords input;
            static_assert(sizeof(input)==sizeof(words));
            std::memcpy(&input,words,sizeof(input));
            auto first = layer3<true,2>(input,job.q,bank,2+side);
            auto second = layer2<true,2>(first,job.q,bank,2+side);
            std::memcpy(words,&second,sizeof(words));
            for (int i=0; i<16; ++i) {
                const U encoded = U(group[i/4].x[side][i%4][bit]);
                assert(I(words[i])+job.panel.shift==encoded);
                ++inverse_words;
            }
        }
}

void check_edges(const Compact& bank, const Case& job) {
    const S q = job.q;
    const U shift = job.panel.shift;
    const S low = -job.pad, high = q+job.pad-(shift==3u*q);
    for (int side=0; side<2; ++side) {
        const auto roots = layer_roots<true,2,2>(&bank,2+side);
        for (int t=0; t<4; ++t) {
            const auto twin = job.panel.first[t];
            const Root w = side ? twin.b : twin.a;
            auto compare = [&](S a, S b) {
                S x = a, y = b;
                join<false>(x,y,roots.group[t],q,-q,t&1,false,true,true);
                encode_join(a,b,w,q,t&1,shift);
                assert(I(x)+shift==U(a) && I(y)+shift==U(b));
                edge_words += 2;
            };
            for (S a : {low,0,q,high})
                for (S b : {low,0,q,high}) compare(a,b);
            // The smallest positive difference with a quotient half tie.
            const U scale = U(w.quotient);
            assert(scale!=0);
            const U delta = (1u<<31)/(scale & (0u-scale));
            if (delta<=U(high-low)) {
                assert(delta*scale==(1u<<31));
                compare(low,low+S(delta));
                compare(low+S(delta),low);
                ties += 2;
            }
        }
    }
}

template<bool Before, bool Inverse>
void baseline(U* data, const Compact* bank, S* scratch) {
    ColumnWords sent[512];
    auto phase = [&](int lane, bool capture) {
        column_phase<Before,Inverse,false>(data,data,bank,bank->first[0].value,
                                           scratch,lane,sent,capture);
    };
    if constexpr (Before != Inverse)
        for (int lane=0; lane<512; ++lane) phase(lane,true);
    for (int lane=0; lane<512; ++lane) phase(lane,false);
}

template<bool Inverse>
void tensor(U* data, const Compact* bank, const Case& job, int fault) {
    Quad scratch[2048];
    const Panel& panel = job.panel;
    Coefficients table[32];
    for (int k=0; k<32; ++k) table[k] = {panel.head[k],panel.tail[k]};
    if constexpr (Inverse)
        for (int lane=0; lane<512; ++lane) inner<true>(data,scratch,bank,lane,job.q);
    for (int lane=0; lane<512; lane+=4) {
        Frame group[4];
        for (int t=0; t<4; ++t) group[t] = read<Inverse>(data,scratch,&panel,lane+t,job.q);
        if constexpr (Inverse) check_inverse(group,scratch,lane,bank,job);
        for (int t=0; t<4; ++t) {
            Frame result = evaluate<Inverse>(group,t,table,panel.unit,job.q);
            write<Inverse>(data,scratch,&panel,lane+t,job.q,result);
        }
    }
    if constexpr (!Inverse) {
        if (fault==1)
            for (int k=0; k<1024; ++k) std::swap(scratch[k],scratch[k+1024]);
        for (int lane=0; lane<512; ++lane) inner<false>(data,scratch,bank,lane,job.q);
    }
}

// For a complete field, hold the 128 packets in the generated physical order.
// For a small comparison check just one half of one packet.
template<bool Inverse>
int columns(Image& ref, Image& trial, const Compact& bank, const Case& job, int fault=0) {
    int bad = 0;
    const int packets = ref.size()==plane ? 1 : 256;
    for (int packet=0; packet<packets; ++packet) {
        const int base = plane*(packet/2)+16*(packet&1);
        S scratch[8192];
        U* a = ref.data()+base;
        U* b = trial.data()+base;
        baseline<true,Inverse>(a,&bank,scratch);
        baseline<false,Inverse>(a,&bank,scratch);
        tensor<Inverse>(b,&bank,job,fault);
        for (int r=0; r<512; ++r) {
            const int i = (r%32)/4;
            const bool flipped = (i&2) && (r&2);
            const bool negative = !Inverse && ((i==5 || i==7) != flipped);
            const int sign = negative && fault!=2 ? -1 : 1;
            for (int c=0; c<16; ++c) {
                int j = 32*r+c;
                const S value = S(b[j]);
                if (Inverse) assert(std::abs(I(value)) <= job.limit);
                bad += (I(value)-sign*I(S(a[j])))%job.q != 0;
            }
        }
    }
    if (!fault) assert(!bad);
    return bad;
}

using Middle = std::array<std::array<S,16>,256>;

template<int From, int To, bool Inverse>
void exchange_middle(Middle& words, int row) {
    TileWord scratch[1088];
    for (int lane=0; lane<256; ++lane) {
        int mask = Inverse && From==16 ? inverse_mask(16*row+lane/16) : 0;
        store_middle<From>(words[lane].data(),scratch,lane,mask);
    }
    for (int lane=0; lane<256; ++lane) {
        int mask = 0;
        if (!Inverse) mask = To==16 ? forward_mask(16*row+lane/16) : (lane&2)*4;
        load_middle<To>(words[lane].data(),scratch,lane,mask);
    }
}

void square(Image& image, const Bank* bank) {
    const S q = bank->first[0].value;
    const int stride = 8*plane;
    for (int block=0; block<512; ++block) {
        int physical = physical_row(block);
        int row = row_start(physical);
        Middle words;
        for (int lane=0; lane<256; ++lane) {
            int u = outer_lane(lane);
            int pos = (u/32)*plane+physical*32+u%32;
            for (int j=0; j<16; ++j)
                words[lane][j] = S(image[pos+(j^forward_mask(row))*stride]);
            run<false,4,512>(words[lane].data(),q,bank,row);
        }
        exchange_middle<256,16,false>(words,row);
        for (int lane=0; lane<256; ++lane)
            run<false,4,8192>(words[lane].data(),q,bank,row*16+lane/16);
        exchange_middle<16,1,false>(words,row);
        for (int lane=0; lane<256; ++lane) {
            int start = row*256+lane;
            auto data = words[lane].data();
            run<false,1,folded_transform::deep>(data,q,bank,start);
            terminal(data,q,bank,start);
        }
        exchange_middle<1,16,true>(words,row);
        for (int lane=0; lane<256; ++lane)
            run<true,4,8192>(words[lane].data(),q,bank,row*16+lane/16);
        exchange_middle<16,256,true>(words,row);
        for (int lane=0; lane<256; ++lane) {
            run<true,4,512>(words[lane].data(),q,bank,row);
            int u = outer_lane(lane);
            int pos = (u/32)*plane+physical*32+u%32;
            for (int j=0; j<16; ++j)
                image[pos+(j^inverse_mask(row))*stride] = U(words[lane][j]);
        }
    }
}

void connected(const Bank* bank, const Compact& compact, const Case& fwd, const Case& inv) {
    const S q = fwd.q;
    Image ref(full), trial(full);
    for (int j=0; j<full; ++j) {
        ref[j] = rng()%(2u*q-1)-U(q-1);
        trial[j] = ref[j]+2u*q;
        assert(I(S(ref[j]))+2*I(q) == trial[j]);
    }
    columns<false>(ref,trial,compact,fwd);
    square(ref,bank);
    square(trial,bank);
    for (int j=0; j<full; ++j)
        assert((I(S(ref[j]))-S(trial[j]))%q==0);
    columns<true>(ref,trial,compact,inv);
    int different = 0;
    for (int j=0; j<full; ++j) different += ref[j]!=trial[j];
    std::cout << "Complete square, q, matched residues, changed representatives "
              << q << ' ' << full << ' ' << different << '\n';
}
} // namespace

int main() {
    check_carry<1>();
    check_carry<3>();
    std::array<Case,64> forward, inverse;
    for (auto& job : forward) job = load_panel();
    for (auto& job : inverse) job = load_panel();
    auto bank = std::make_unique<Bank>();
    int totals[3]{};
    for (int f=0; f<64; ++f) {
        auto& front = forward[f];
        auto& back = inverse[f];
        const S q = front.q;
        assert(q==back.q && q>0);
        make_roots(bank.get(),q);
        Compact compact{};
        for (int lane=0; lane<320; ++lane) copy_vector(compact,*bank,lane);
        roots_for<false>(front.panel,compact);
        roots_for<true>(back.panel,compact);
        check_edges(compact,back);
        Image input(plane);
        for (int j=0; j<plane; ++j)
            input[j] = j%19==0 ? U(q-1) : j%19==1 ? U(1-q) : U(rng()%(2u*q-1))-(q-1);
        for (int fault=0; fault<=2; ++fault) {
            Image ref = input, trial = input;
            for (auto& x : trial) x += 2u*q;
            int failed = columns<false>(ref,trial,compact,front,fault);
            assert(!fault || failed);
            totals[fault] += failed;
        }
        for (auto& x : input) x = U(rng()%2000001)-1000000;
        auto other = input;
        columns<true>(input,other,compact,back);
        if (f==0 || f==63) connected(bank.get(),compact,front,back);
    }
    assert(carry_words==2*64*11 && inverse_words==64*8192+2*full);
    assert(ties>0 && edge_words==2*(64*8*16+ties));
    std::cout << "Carry words, inverse words, edge words, half ties "
              << carry_words << ' ' << inverse_words << ' ' << edge_words << ' ' << ties << '\n';
    std::cout << "Tile outputs and failed comparisons by fault " << 2*64*8192 << ' '
              << totals[0] << ' ' << totals[1] << ' ' << totals[2] << '\n';
}
