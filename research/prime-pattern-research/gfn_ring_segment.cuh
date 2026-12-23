// Included in pair_trial after Signed. The octet and ring share roots and draws.
void ring_resources() {
    static_assert(ring::blocks == 76 && ring::threads == 512);
    int ordinal = 0;
    cudaDeviceProp device{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&device,ordinal));
    require(device.major==7 && device.minor==5 && device.multiProcessorCount==40 &&
            device.cooperativeLaunch,"expected cooperative launch on 40 sm_75 multiprocessors");
    resource(10,ring::pipeline<1>,ring::threads);
    resource(11,ring::pipeline<3>,ring::threads);

    // The CUDA runtime reports local storage. The assembler log supplies
    // the separate stack-frame and spill-load/store counts.
    const auto verify = [&](auto kernel) {
        cudaFuncAttributes attr{};
        check(cudaFuncGetAttributes(&attr,kernel));
        require(attr.binaryVersion==75 && attr.maxThreadsPerBlock>=ring::threads &&
                attr.numRegs<=64 && attr.sharedSizeBytes<=32768 && attr.localSizeBytes==0,
                "ring kernel resource limit");
        int active = 0;
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,ring::threads,0));
        require(active==2 && active*device.multiProcessorCount>=ring::blocks,
                "ring grid cannot reside concurrently");
    };
    verify(ring::pipeline<1>);
    verify(ring::pipeline<3>);
}

double ring_slice(Signed& engine, U* scratch, const U* multipliers, int count) {
    namespace kernels = pair_transform::oct_detail;
    require(count>0,"empty ring slice");
    for (int i=0; i<count; ++i)
        require(multipliers[i]==1 || multipliers[i]==3,"unsupported ring multiplier");
    const dim3 grid(256,pair_transform::fields);
    const auto one = reinterpret_cast<const void*>(ring::pipeline<1>);
    const auto three = reinterpret_cast<const void*>(ring::pipeline<3>);
    void* args[] = {&engine.work,&scratch,&engine.roots,&engine.draws};
    return elapsed([&] {
        kernels::columns<false><<<grid,512>>>(engine.work,engine.input,engine.roots);
        check(cudaGetLastError());
        for (int i=0; i<count; ++i) {
            kernels::middle<<<dim3(512,pair_transform::fields),256>>>(engine.work,engine.roots);
            check(cudaGetLastError());
            if (i+1<count) {
                const void* kernel = multipliers[i]==3 ? three : one;
                check(cudaLaunchCooperativeKernel(kernel,ring::blocks,ring::threads,args,0,nullptr));
            }
        }
        // Materialize an ordinary signed image for the next slice or audit.
        kernels::columns<true><<<grid,512>>>(engine.work,engine.work,engine.roots);
        check(cudaGetLastError());
        oct_carry::launch<true>(engine.work,nullptr,engine.draws,engine.input,nullptr,
                                multipliers[count-1]);
    },count);
}
