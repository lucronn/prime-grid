#include <cuda_runtime.h>
#include "gfn_discovery_match.h"
#include "gfn_discovery_match_warm.h"
#include "gfn_discovery_match_prepare.cuh"

namespace {
U steps[2][396];
int completed = 0, slices = 0, active = -1;
Buffers& live = arms[1];

// Reuse the two control images after the warmup checks. Neither control
// shares its output or parity planes with the timed arm.
Buffers& reference(int phase) {
    return arms[2*phase];
}

void verify_image(const U* image, const uint8_t* bits) {
    check(cudaMemset(alarm,0,sizeof(U)));
    compare<<<words/256,256>>>(live.input,image,image,live.parity,bits,bits,alarm);
    check(cudaGetLastError());
    U mask = ~0u;
    check(cudaMemcpy(&mask,alarm,sizeof(U),cudaMemcpyDeviceToHost));
    require(mask==0,"parity replay mismatch");
}
}

namespace parity_match {
void prepare() {
    prepare_warm();
    for (int phase=0; phase<2; ++phase) {
        const int count = 12*(33-phase);
        int triples = 0;
        for (int i=0; i<count; ++i) {
            const bool triple = !phase && exponent_bits[29+i]=='1';
            steps[phase][i] = triple ? 3 : 1;
            triples += triple;
        }
        auto& expected = reference(phase);
        restore(expected,phase);
        parity_segment::advance(expected,steps[phase],count,false);
        check(cudaDeviceSynchronize());
        std::printf("PARITY BLOCK %d %d %d\n",phase,count,triples);
    }
}

void begin(int round, int phase) {
    require(active==-1 && round==completed/2 && round<20 &&
            phase==((completed%2)^DITHER_REVERSE),"parity phase order");
    active = phase;
    restore(live,phase);
    verify_image(start[phase],start_bits[phase]);
}

double measure(int part, int count) {
    require(active>=0 && count==33-active && part==slices-12*completed && part<12,
            "parity slice order");
    ++slices;
    return parity_segment::measure(live,steps[active]+part*count,count,true);
}

void end() {
    require(active>=0 && slices==12*(completed+1),"incomplete parity block");
    const auto& expected = reference(active);
    verify_image(expected.input,expected.parity);
    ++completed;
    active = -1;
}

void release() {
    require(active==-1 && completed==40 && slices==480,"incomplete parity replay");
    free_buffers();
    std::printf("PARITY END %d %d %d %d\n",completed,slices,words,length);
}
}
