// The build script specializes the existing OpenCL sieve for divisors
// of 2^(3m)+1, including the single row where 6m is 4 rather than 0 mod 8.
#include "sieve.h"
#include <iomanip>

void control_case(Gpu& gpu, U m, W k) {
    U p = 3*m;
    W q = 2*W(p)*k+1;
    require(q>sieve_limit && admissible(p,1,k,false),"bad control");
    Run run(gpu,p,false,1);
    std::vector<Block> tests = {{k,(W(1)<<32)|1}};
    W before = std::min<W>(width-1,(k-1)/wheel);
    tests.push_back({k-before*wheel,(W(1)<<32)|width});
    auto found = run.execute(tests,true,"control");
    require(std::count(found.begin(),found.end(),k)==2,"missed known factor");
}

void interval(Gpu& gpu,U m, U from, U to) {
    U p=3*m;
    require(m>=166096404 && m<=357913941 && m%2==0, "bad m");
    require(from<to && to<=64,"invalid interval");
    const W first = from ? ((Big(1)<<from)-2)/(2*p)+1 : 1;
    const W last = ((Big(1)<<to)-2)/(2*p);
    auto jobs=schedule(p,first,last,false);
    require(jobs.size()>=Run::audit_size,"too few blocks");
    std::vector<Block> sample;
    for (U i=0; i<Run::audit_size; ++i)
        sample.push_back(jobs[(jobs.size()-1)*i/(Run::audit_size-1)]);
    Run run(gpu,p,false,1);
    std::cout<<"interval m="<<m<<" first="<<first<<" last="<<last<<std::endl;
    run.execute(sample,true,"sample");
    run.execute(jobs,false,"interval");
}

int main(int argc, char** argv) try {
    require(argc==4,"expected kernel, lower and upper bit limits");
    Gpu gpu(argv[1]);
    std::cout<<std::setprecision(10);
    // Odd k, even k, and Keller's known q=77309411329 for m=2^28.
    control_case(gpu,162,5);
    control_case(gpu,1728,486);
    control_case(gpu,268435456,48);
    U m;
    while (std::cin>>m) interval(gpu,m,std::stoul(argv[2]),std::stoul(argv[3]));
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
