// One Montgomery test for all eligible exponents in an overlapping progression.
#include "power.hpp"
#include <bit>
#include <iostream>

struct Work {
    SmallPowers power;
    std::array<Wide,lanes> inputs{};
    unsigned used = 0;
    Word total = 0;
    Word sum = 0;
    Word exponent;

    explicit Work(Word e) : power(e),exponent(e) {}

    void flush() {
        if (!used) return;
        for (unsigned i=used; i<lanes; ++i) inputs[i]=inputs[0];
        std::array<Wide,lanes> output{};
        power.compute(inputs,output);
        for (unsigned i=0; i<used; ++i) {
            const Word q=inputs[i], residue=output[i];
            if (residue==1) std::cout<<"hit "<<q<<' '<<exponent<<'\n';
            if (total<3 || total%32749==0)
                std::cout<<"sample "<<q<<' '<<exponent<<' '<<residue<<'\n';
            ++total;
            sum+=(q-1);
        }
        used=0;
    }

    void submit(Word q) {
        inputs[used++]=q;
        if (used==lanes) flush();
    }
};

void scan(Word m, Word first, Word last, unsigned overlap, unsigned delta) {
    if (m<4 || m%4 || !first || first>last || delta>=32 ||
        (Wide(10)*m<<delta)>=(Wide(1)<<62) || Wide(20)*m*last+1>=(Wide(1)<<63))
        throw std::invalid_argument("unsupported progression");
    const Word stride=20*m;
    const auto strikes=prepare(stride);
    std::vector<Work> jobs;
    for (unsigned d=0; d<=delta; ++d) jobs.emplace_back(10*m<<d);
    std::vector<uint8_t> marked(block);
    std::cout<<"start "<<m<<'\n';
    for (Word lo=first; lo<=last; lo+=block) {
        const Word count=std::min<Word>(block,last-lo+1);
        std::fill_n(marked.begin(),count,0);
        for (auto [s,residue] : strikes) {
            const Word start=(residue+s-lo%s)%s;
            for (Word j=start; j<count; j+=s) marked[j]=1;
        }
        if (overlap) {
            for (Word j=(overlap-lo%overlap)%overlap; j<count; j+=overlap) marked[j]=1;
        }
        for (Word j=0; j<count; ++j) {
            if (marked[j]) continue;
            Word k=lo+j;
            unsigned d=std::min<unsigned>(delta,std::countr_zero(k));
            jobs[d].submit(stride*k+1);
        }
    }
    for (auto& job : jobs) {
        job.flush();
        std::cout<<"count "<<job.exponent<<' '<<job.total<<' '<<job.sum<<'\n';
    }
    std::cout<<"end\n";
}

int main() {
    Word m,first,last;
    unsigned overlap,delta;
    while (std::cin>>m>>first>>last>>overlap>>delta) scan(m,first,last,overlap,delta);
    return std::cin.eof() ? 0 : 1;
}
