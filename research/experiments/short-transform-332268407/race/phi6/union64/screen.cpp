#include <bit>
#include <iomanip>
#include "sieve.h"

// Independent GMP exponent for the sample audit. The OpenCL implementation
// infers this from the bottom five bits, which are fixed throughout a block.
W reference_power(U p, W k, U gap) {
    if (k%32) gap=std::min(gap,U(std::countr_zero(k)-1));
    return W(p)<<gap;
}

void trial(Gpu& gpu, U m, U gap, U exclude, W first, W last) {
    require(m%4==0 && m>=10000 && m<=357913941 && gap<=23,"invalid exponent");
    U p=3*m;
    require(first>=1 && first<=last && Big(2*p)*last+1<(Big(1)<<64),"factor out of range");
    require(!exclude || wheel%exclude==0,"wheel does not preserve overlap");
    require(!gap || wheel%32==0,"wheel does not preserve shift");
    Run run(gpu,p,false,1);
    if (gap) {
        run.max_gap=gap;
        gpu.arg(4,W(gap));
    }
    if (first==last) {
        W k=first;
        require(!exclude && k%2==0 && admissible(p,1,k,false),"bad control");
        W offset=std::min<W>(width-1,(k-1)/wheel);
        std::vector<Block> jobs={{k,(W(1)<<32)|1},
                                 {k-wheel*offset,(W(1)<<32)|(offset+1)}};
        auto found=run.execute(jobs,true,"control");
        require(std::count(found.begin(),found.end(),k)==2,"missed known divisor");
        return;
    }
    auto jobs=schedule(p,first,last,false);
    if (exclude) {
        std::erase_if(jobs,[exclude](Block b){return b.start%exclude==0;});
    }
    require(jobs.size()>=Run::audit_size,"too few blocks");
    std::vector<Block> sample;
    for (U i=0; i<Run::audit_size; ++i)
        sample.push_back(jobs[(jobs.size()-1)*i/(Run::audit_size-1)]);
    run.execute(sample,true,"sample");
    run.execute(jobs,false,"interval");
}

int main(int argc,char **argv) try {
    require(argc==2,"expected kernel path");
    Gpu gpu(argv[1]);
    std::cout<<std::setprecision(10);
    U m, gap, exclude;
    W first, last;
    while (std::cin>>m>>gap>>exclude>>first>>last)
        trial(gpu,m,gap,exclude,first,last);
    require(std::cin.eof(),"malformed input");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
