    // Stream a long sieve through a short queue. At most 255 survivors
    // remain after a chunk, in addition to the next 4096 possible hits.
    // Every thread reads and moves only slots congruent to lane mod 256.
    U done = 0;
    for (U begin = 0; begin < length; begin += 4096) {
        const U base = begin + lane*16;
        if (base < length) {
            U mask = (~marked[base>>5] >> (base & 31)) & 65535;
            if (base+16 > length) mask &= (1u << (length-base))-1;
            if (mask) {
                U pos = atomicAdd(&used, __popc(mask))-done;
                do {
                    offsets[pos++] = static_cast<unsigned short>(base + __ffs(mask)-1);
                    mask &= mask-1;
                } while (mask);
            }
        }
        __syncthreads();
        const U available = used-done;
        const U run = begin+4096 >= length ? available : available & ~255u;
        for (U i=lane; i<run; i+=256) {
            const W k = (block.start + wheel*U(offsets[i]))*m;
            const ulonglong2 value = inverse_power28(p, k);
            if (value.x==1 && !value.y) {
                const U pos = atomicAdd(nhits, 1u);
                if (pos<128) hits[pos] = k;
            }
            if (checks) checks[W(blockIdx.x)*Width + done+i] = Sample{k,value.x,value.y};
        }
        if (lane < available-run) offsets[lane] = offsets[lane+run];
        done += run;
        __syncthreads();
    }
    if (lane==0) counts[blockIdx.x] = done;
}
