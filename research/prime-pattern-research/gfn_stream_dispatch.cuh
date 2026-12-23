// Included inside the chain probe's anonymous namespace.
using Compact = hinted::ColumnBank;
static_assert(hinted::blocks == 40 && normal::blocks == 40);
static_assert(hinted::block_threads == 1024 && normal::block_threads == 1024);
static_assert(hinted::shared_bytes == 65536 && normal::shared_bytes == 65536);
static_assert(hinted::scratch_words == normal::scratch_words &&
              hinted::scratch_words * 3 == ring::scratch_words * 4);

void stream_resources(char arm, int multiplier, const void* kernel) {
    constexpr int shared = hinted::shared_bytes;
    constexpr int threads = hinted::block_threads;
    check(cudaFuncSetAttribute(kernel,cudaFuncAttributeMaxDynamicSharedMemorySize,shared));
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,threads,shared));
    std::printf("STREAM %c %d %d %d %zu %zu %d %d\n",arm,multiplier,attr.binaryVersion,
                attr.numRegs,attr.sharedSizeBytes+shared,attr.localSizeBytes,
                attr.maxThreadsPerBlock,active);
    require(attr.binaryVersion==75 && attr.numRegs>0 && attr.numRegs<=64 &&
            attr.maxThreadsPerBlock==threads && attr.maxDynamicSharedSizeBytes>=shared &&
            attr.sharedSizeBytes==0 && attr.localSizeBytes==0 && active==1,
            "retimed pipeline residency or local memory");
}

Compact* stream_roots() {
    const auto full = pair_transform::roots();
    std::vector<Compact> compact(fields);
    for (int field=0; field<fields; ++field) {
        auto& dst = compact[field];
        std::memcpy(dst.first,full[field].first,sizeof(dst.first));
        std::memcpy(dst.inverse,full[field].inverse,sizeof(dst.inverse));
    }
    auto* device = allocate<Compact>(fields);
    check(cudaMemcpy(device,compact.data(),fields*sizeof(Compact),cudaMemcpyHostToDevice));
    return device;
}

template<int A>
void stream_boundary(int arm, U* work, U* scratch, Bank* roots,
                     Compact* packed, uint16_t* draws) {
    if (arm==0) {
        void* args[] = {&work,&scratch,&roots,&draws};
        check(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(ring::pipeline<A>),
                                          ring::blocks,ring::threads,args,0,nullptr));
        return;
    }
    const auto kernel = arm==1 ? hinted::pipeline<A> : normal::pipeline<A>;
    void* args[] = {&work,&scratch,&packed,&draws};
    check(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(kernel),
                                      hinted::blocks,hinted::block_threads,args,
                                      hinted::shared_bytes,nullptr));
}
