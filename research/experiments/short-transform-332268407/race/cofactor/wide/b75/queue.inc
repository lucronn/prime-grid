    Masks masks;
    const U count = masks.collect(marked,lane,length);
    const U start = atomicAdd(&used,count);
    __syncthreads();
    if (lane == 0) counts[blockIdx.x] = used;
    for (U base = 0; base < used; base += Masks::page) {
        masks.scatter(offsets,lane,start,base);
        __syncthreads();
        for (U i = lane; i < Masks::page && base+i < used; i += 256) {
            const W k = (block.start + wheel*U(offsets[i]))*m;
            // The fixed-exponent kernel is only launched with p=target.
            const auto value = Fixed ? specialized_power(k) : inverse_power28(p,k);
            if (checks) checks[W(blockIdx.x)*65536+base+i] = {k,value.x,value.y};
            if (value.x == 1 && !value.y) {
                const U pos = atomicAdd(nhits,1u);
                if (pos < 128) hits[pos] = k;
            }
        }
        __syncthreads();
    }
}
