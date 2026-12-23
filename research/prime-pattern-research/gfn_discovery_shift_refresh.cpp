// Matched host redraw from a frozen compact image at the physical ring length.
#include "gfn_discovery_shift_checkpoint.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <ctime>
#include <iostream>
#include <random>

namespace {
using namespace checkpoint::detail;
using Image = std::vector<U>;
using Draws = std::vector<uint16_t>;
using Carries = std::vector<int16_t>;
using Clock = std::chrono::steady_clock;

struct Fixture {
    Redraw refresh;
    Image image = Image(11*length);
    Carries carries = Carries(length);
    Draws draws = Draws(length);
    std::mt19937 rng{U(20261221641ULL)};

    explicit Fixture(bool planes) {
        const Big base = 512*refresh.s;
        std::vector<Signed> rows;
        std::vector<I> signs;
        Big digit;
        std::size_t widened = 0;
        while (std::cin>>digit) {
            Signed row;
            for (int j=0; j<11; ++j) {
                const I q = compact[j];
                I w = mod(residue(digit,q)*scale[j],q);
                if (w && (rng()&1)) w -= q;
                if (j<5 && 16*std::abs(w)<q) {
                    w += w<0 ? -q : q;
                    ++widened;
                }
                row[j] = w;
            }
            auto terms = lift(row);
            const I c = carry(terms);
            assert(abs(digit)<=base && signed_matches(row,digit,true));
            assert(abs(512*digit-base*c)+512<base);
            rows.push_back(row);
            signs.push_back(c);
        }
        assert(rows.size()==8200 && widened>0);
        std::uniform_int_distribution<std::size_t> sample(0,rows.size()-1);
        for (std::size_t i=0; i<length; ++i) {
            auto id = sample(rng);
            if (i==0) id = rows.size()-1;
            if (i+1==length) id = 8192;
            carries[i] = int16_t(signs[id]);
            for (int j=0; j<11; ++j) image[j*length+i] = U(rows[id][j]);
        }
        assert(carries.back()==-512);
        Retained cold;
        const auto first = read_input(image,0);
        assert(cold.outgoing(refresh,first,carries.front(),-carries.back(),4)==0);
        std::size_t exact = 0;
        assert(refresh.outgoing(first,4,exact)==-1 && exact==1);
        if (planes) rng.seed(U(20261221642ULL));
        std::cout << "Widened panel words " << widened << std::endl;
    }

    template<bool Reuse>
    Retained run(Image& output) const {
        Retained counts;
        auto outgoing = [&](std::size_t i, const Signed& row) {
            if constexpr (Reuse) {
                const I index = Retained::bucket(carries[i],draws[i]);
                if (Retained::resolved(index)) return index>>13;
            }
            ++counts.projected;
            return refresh.outgoing(row,draws[i],counts.exact);
        };
        const I final = outgoing(length-1,read_input(image,length-1));
        I incoming = -final;
        for (std::size_t i=0; i<length; ++i) {
            const Signed row = read_input(image,i);
            const I h = i+1==length ? final : outgoing(i,row);
            const Signed result = adjust(row,h,incoming);
            for (int j=0; j<11; ++j) output[j*length+i] = U(result[j]);
            incoming = h;
        }
        return counts;
    }

    // The offset table is odd under simultaneous sign reversal. The five
    // variable fields divide B and have no dependence on the outgoing sign.
    void apply(int j, const int8_t* signs, U* output) const {
        const int q = int(compact[j]);
        const U limit = U((compact[j]*(j<5 ? 17 : 16)-1)/16);
        const int previous = int(adjustment[5][j]);
        const int alone = int(adjustment[7][j]);
        const int like = int(adjustment[8][j]);
        const int unlike = int(adjustment[6][j]);
        const U* source = image.data()+j*length;
        U bad = 0;
        for (std::size_t i=0; i<length; ++i) {
            const int prior = signs[i], h = signs[i+1];
            int offset = prior*previous;
            if (j>=5 && h!=0) {
                const int both = prior==h ? like : unlike;
                offset = h*(prior ? both : alone);
            }
            const U raw = source[i];
            bad |= U(raw+limit>2*limit);
            const int w = int(raw+U(offset));
            output[i] = U(w>=q ? w-q : (w<=-q ? w+q : w));
        }
        require(!bad,"invalid source plane");
    }

    template<bool Reuse>
    Retained planes(Image& output, std::vector<int8_t>& signs) const {
        Retained counts;
        for (std::size_t i=0; i<length; ++i) {
            bool project = true;
            I h = 0;
            if constexpr (Reuse) {
                const I index = Retained::bucket(carries[i],draws[i]);
                h = index>>13;
                project = !Retained::resolved(index);
            }
            if (project) {
                // A resident redraw rounds e directly, even when the centered
                // representation chosen by a cold import would round differently.
                Signed row{};
                for (int j=0; j<6; ++j) row[j] = int32_t(image[j*length+i]);
                ++counts.projected;
                h = refresh.outgoing(row,draws[i],counts.exact);
            }
            require(std::abs(h)<=1,"invalid projection");
            signs[i+1] = int8_t(h);
        }
        signs[0] = -signs[length];
        for (int j=0; j<11; ++j) apply(j,signs.data(),output.data()+j*length);
        return counts;
    }
};

template<bool Reuse>
void measure(int pair, const Fixture& state, Image& result, std::vector<int8_t>& signs) {
    const auto cpu = std::clock();
    const auto begin = Clock::now();
    const Retained counts = signs.empty() ? state.run<Reuse>(result) : state.planes<Reuse>(result,signs);
    const std::chrono::duration<double> elapsed = Clock::now()-begin;
    const double used = double(std::clock()-cpu)/CLOCKS_PER_SEC;
    assert(Reuse ? (counts.projected>0 && counts.projected<length) : counts.projected==length);
    std::cout << pair << ' ' << Reuse << ' ' << elapsed.count() << ' ' << used << ' '
              << counts.projected << ' ' << counts.exact << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    const bool split = argc==2 && std::string(argv[1])=="--planes";
    assert(argc==1 || split);
    Fixture state(split);
    std::vector<int8_t> signs(split ? length+1 : 0);
    Image direct(state.image.size()), retained(state.image.size());
    std::cout.precision(10);
    for (int pair=-1; pair<8; ++pair) {
        for (auto& draw : state.draws) draw = uint16_t(8*(state.rng()&8191)+4);
        if (pair==-1) state.draws.front() = 4;
        if (pair%2==0) {
            measure<false>(pair,state,direct,signs);
            measure<true>(pair,state,retained,signs);
        } else {
            measure<true>(pair,state,retained,signs);
            measure<false>(pair,state,direct,signs);
        }
        assert(direct==retained);
        if (split && pair==-1) {
            state.run<false>(direct);
            assert(direct==retained);
        }
    }
}
