// Included inside pair_trial after Phase. Save only inputs to the next step.
// The six-field engine verifies the two reference endpoints before replay.
struct SoakImage {
    U* paired;
    U* rounded;
    U* warp;
    uint8_t* parity;
};

SoakImage live_image(Phase& phase) {
    auto& engine = phase.state.paired;
    return {engine.input,phase.rounded.input,phase.warp.input,engine.parity};
}

__global__ void compare_images(SoakImage actual, SoakImage expected, U* alarm) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    U mismatch = 0;
    if (actual.paired[i]!=expected.paired[i]) mismatch |= 1u;
    if (actual.rounded[i]!=expected.rounded[i]) mismatch |= 2u;
    if (actual.warp[i]!=expected.warp[i]) mismatch |= 4u;
    if (i<size && actual.parity[i]!=expected.parity[i]) mismatch |= 8u;
    if (mismatch) atomicOr(alarm,mismatch);
}

void check_image(SoakImage actual, SoakImage expected, U* alarm, const char* message) {
    static_assert(pair_transform::words%256==0);
    check(cudaMemset(alarm,0,sizeof(U)));
    compare_images<<<pair_transform::words/256,256>>>(actual,expected,alarm);
    check(cudaGetLastError());
    U mismatch = 1;
    check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
    require(mismatch==0,message);
}

void copy_image(SoakImage dst, SoakImage src) {
    check(cudaMemcpy(dst.paired,src.paired,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(dst.rounded,src.rounded,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(dst.warp,src.warp,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(dst.parity,src.parity,size,cudaMemcpyDeviceToDevice));
}

void soak(Phase& mixed, Phase& plain, Boundary& boundary) {
    constexpr size_t words = pair_transform::words;
    static_assert(size%sizeof(U)==0 && bytes==words*sizeof(U));
    constexpr size_t stride = 3*words+size/sizeof(U);
    U* storage = allocate<U>(4*stride);
    const auto snapshot = [&](int phase, int endpoint) {
        U* first = storage+(2*phase+endpoint)*stride;
        return SoakImage{first,first+words,first+2*words,
                         reinterpret_cast<uint8_t*>(first+3*words)};
    };

    for (int block=0; block<2; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            Phase& current = phase ? plain : mixed;
            if (block==1) copy_image(snapshot(phase,0),live_image(current));
            current.measure(boundary,phase,block);
            if (block==1) copy_image(snapshot(phase,1),live_image(current));
        }
    }

    for (int round=0; round<12; ++round) {
        for (int j=0; j<2; ++j) {
            const int phase = j^DITHER_REVERSE;
            Phase& current = phase ? plain : mixed;
            const Block plan(phase,1);
            const auto start = snapshot(phase,0);
            copy_image(live_image(current),start);
            check_image(live_image(current),start,boundary.alarm,"soak restore mismatch");
            std::printf("REPLAY %d %d %d %d\n",round,phase,plan.count,plan.triples);
            current.timed_slices(plan,(round&1)^phase^DITHER_REVERSE,round);
            check_image(live_image(current),snapshot(phase,1),boundary.alarm,"soak endpoint mismatch");
            std::printf("MATCH %d %d\n",round,phase);
        }
    }
    check(cudaFree(storage));
}
