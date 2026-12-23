// Artificial positive controls span both sides of the R/2 and R/3 boundaries.
struct Control { W k, entry; U shift; };
#include "controls.h"
constexpr U positive_count = sizeof(positives)/sizeof(Control);
__constant__ Control probes[positive_count];

__global__ void positive_kernel(Sample* samples) {
    U i=threadIdx.x;
    Control p=probes[i];
    samples[i]={phi64_power(p.k,p.entry,p.shift),phi64_minus_one(p.k)};
}

void check_controls(Scan& scan) {
    check(cudaMemcpyToSymbol(probes,positives,sizeof(positives)));
    positive_kernel<<<1,positive_count>>>(scan.sample);
    check(cudaGetLastError());
    Sample samples[positive_count];
    check(cudaMemcpy(samples,scan.sample,sizeof(samples),cudaMemcpyDeviceToHost));
    for (U i=0; i<positive_count; ++i) {
        const auto p=positives[i];
        const W q=stride*p.k+1;
        const W unit=(Big(1)<<64)%q;
        const W x=power((Big(p.entry)<<p.shift)%q,1<<20,q);
        require(x!=q-1 && power(x,5,q)==q-1,"wrong positive control");
        require(samples[i].value==q-unit && samples[i].minus==q-unit,"missing power");
        std::printf("positive %llu %llu\n",Count(p.k),Count(q-unit));
    }
}
}

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    Scan scan;
    check_controls(scan);
    Group group{0};
    for (U b=63; b<=64 && !group.empty(); ++b) group=scan.band(group,b);
    if (group.empty()) std::puts("exhausted");
    else std::printf("survivor %u 64\n",inputs[0].rank);
    std::puts("PASS");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
