// Included inside the probe namespace. C and D use identical ordinary kernels.
// R replaces only the boundaries between successive squares in one slice.
__global__ void compare_chain(const U* control, const U* cooperative, const U* duplicate,
                              U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    const U expected = control[i];
    const U mask = U(cooperative[i]!=expected) | (U(duplicate[i]!=expected)<<1);
    if (mask) atomicOr(alarm,mask);
}

void chain() {
    namespace kernels = pair_transform::detail;
    constexpr U prefix = 0x1384FA3Eu;
    static_assert((prefix>>28)==1 && words%256==0);
    static_assert(sizeof(mixed_words)/sizeof(mixed_words[0])==66);
    auto* roots = allocate<Bank>(fields);
    {
        const auto table = pair_transform::roots();
        check(cudaMemcpy(roots,table.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    auto* work = allocate<U>(words);
    auto* scratch = allocate<U>(ring::scratch_words);
    auto* alarm = allocate<U>(1);
    U* image[] = {allocate<U>(words),allocate<U>(words),allocate<U>(words)};
    U* start[] = {allocate<U>(words),allocate<U>(words)};
    uint16_t* draws[] = {allocate<uint16_t>(n),allocate<uint16_t>(n)};
    check(cudaMemset(scratch,0xa5,ring::scratch_words*sizeof(U)));

    const auto compare = [&](U expected) {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare_chain<<<words/256,256>>>(image[0],image[1],image[2],alarm);
        check(cudaGetLastError());
        U mask = ~0u;
        check(cudaMemcpy(&mask,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        require(mask==expected,"wrong connected endpoint mismatch mask");
    };

    // Refresh into a separate image. Each trajectory keeps its own draws
    // throughout, including the last ordinary carry of every slice.
    U state = 0x54e33f21u;
    std::vector<uint16_t> random(n);
    const auto prepare = [&](int phase) {
        for (auto& value : random) value = uint16_t(next_word(state)>>16);
        check(cudaMemcpy(draws[phase],random.data(),n*sizeof(uint16_t),cudaMemcpyHostToDevice));
        pair_refresh::launch(image[0],nullptr,draws[phase],start[phase],nullptr);
        check(cudaGetLastError());
    };
    const auto advance = [&](int arm, uint16_t* table, const U* multipliers, int count) {
        U* input = image[arm];
        const dim3 grid(256,fields);
        void* args[] = {&work,&scratch,&roots,&table};
        kernels::columns<false><<<grid,512>>>(work,input,roots);
        check(cudaGetLastError());
        for (int step=0; step<count; ++step) {
            kernels::middle<<<dim3(512,fields),256>>>(work,roots);
            check(cudaGetLastError());
            const U a = multipliers[step];
            const bool last = step+1==count;
            if (arm==1 && !last) {
                const void* kernel = a==3 ? reinterpret_cast<const void*>(ring::pipeline<3>)
                                          : reinterpret_cast<const void*>(ring::pipeline<1>);
                check(cudaLaunchCooperativeKernel(kernel,ring::blocks,ring::threads,args,0,nullptr));
            } else {
                kernels::columns<true><<<grid,512>>>(work,work,roots);
                check(cudaGetLastError());
                dither_carry::launch<true>(work,nullptr,table,input,nullptr,a);
                check(cudaGetLastError());
                if (!last) {
                    kernels::columns<false><<<grid,512>>>(work,input,roots);
                    check(cudaGetLastError());
                }
            }
        }
    };

    // Witness three, with the leading exponent bit already consumed.
    check(cudaMemset(image[0],0,bytes));
    for (int j=0; j<fields; ++j) {
        const U q = oriented::primes[j];
        const uint64_t inverse = dither_ntt::detail::power((uint64_t(1)<<32)%q,q-2,q);
        const U initial = U((3*inverse%q)*inverse%q);
        check(cudaMemcpy(image[0]+j*n,&initial,sizeof(U),cudaMemcpyHostToDevice));
    }
    prepare(0);
    U multipliers[33];
    for (int i=0; i<28; ++i) multipliers[i] = ((prefix>>(27-i))&1) ? 3 : 1;
    for (int arm=0; arm<3; ++arm) {
        check(cudaMemcpy(image[arm],start[0],bytes,cudaMemcpyDeviceToDevice));
        advance(arm,draws[0],multipliers,28);
    }
    compare(0);
    const auto damage = [&](U* addr, U mask) {
        U saved;
        check(cudaMemcpy(&saved,addr,sizeof(U),cudaMemcpyDeviceToHost));
        const U wrong = saved^1u;
        check(cudaMemcpy(addr,&wrong,sizeof(U),cudaMemcpyHostToDevice));
        compare(mask);
        check(cudaMemcpy(addr,&saved,sizeof(U),cudaMemcpyHostToDevice));
        compare(0);
    };
    damage(image[0],3);
    damage(image[1]+4096,1);
    damage(image[2]+5*n+247,2);
    damage(image[1]+words-1,1);
    std::printf("CHAIN START %08X 28 %d 4\n",prefix,words);

    prepare(0);
    prepare(1);
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    GpuSensor sensor;
    constexpr char orders[][4] = {"CRD","CDR","RCD","RDC","DCR","DRC"};
    int cursor[2] = {};
    int matched = 0;
    for (int round=0; round<6; ++round) {
        for (int pass=0; pass<2; ++pass) {
            const int phase = pass^(round&1);
            const int count = phase ? 32 : 33;
            sensor.sample(round,phase);
            for (int slice=0; slice<6; ++slice) {
                const int offset = cursor[phase];
                int triples = 0;
                for (int i=0; i<count; ++i) {
                    const int bit = offset+i;
                    const bool triple = !phase && ((mixed_words[bit/48]>>(47-bit%48))&1);
                    multipliers[i] = triple ? 3 : 1;
                    triples += triple;
                }
                const char* order = orders[(slice+round)%6];
                float ms[3] = {};
                for (int j=0; j<3; ++j) {
                    const int arm = order[j]=='C' ? 0 : (order[j]=='R' ? 1 : 2);
                    check(cudaMemcpy(image[arm],start[phase],bytes,cudaMemcpyDeviceToDevice));
                    check(cudaEventRecord(begin));
                    advance(arm,draws[phase],multipliers,count);
                    check(cudaEventRecord(end));
                    check(cudaEventSynchronize(end));
                    check(cudaEventElapsedTime(&ms[arm],begin,end));
                    require(ms[arm]>0 && std::isfinite(ms[arm]),"invalid connected slice time");
                }
                compare(0);
                // Commit the control endpoint once, after both comparisons.
                check(cudaMemcpy(start[phase],image[0],bytes,cudaMemcpyDeviceToDevice));
                cursor[phase] += count;
                ++matched;
                std::printf("CHAIN %d %c %d %s %d %d %d %.9f %.9f %.9f\n",
                            round,phase ? 'P' : 'M',slice,order,offset,count,triples,
                            ms[0],ms[1],ms[2]);
            }
        }
    }
    require(matched==72 && cursor[0]==1188 && cursor[1]==1152,"incomplete chain schedule");
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    for (auto* p : draws) check(cudaFree(p));
    for (auto* p : start) check(cudaFree(p));
    for (auto* p : image) check(cudaFree(p));
    check(cudaFree(alarm));
    check(cudaFree(scratch));
    check(cudaFree(work));
    check(cudaFree(roots));
    std::printf("CHAIN END %d %d %d %d\n",matched,cursor[0],cursor[1],2*matched);
}
