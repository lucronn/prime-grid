// A thread handles one word from each of the eight 8192-position rows.
// Its one reservation includes every surviving bit in all eight words.
struct Masks {
    U words[8];
    static constexpr U page = 6144;

    __device__ __forceinline__ U collect(const U* marked, U lane, U length) {
        U count = 0;
        #pragma unroll
        for (U i = 0; i < 8; ++i) {
            const U index = 256*i + lane;
            const U begin = 32*index;
            U bits = begin < length ? ~marked[index] : 0;
            if (begin < length && length < begin+32)
                bits &= (1u << (length-begin))-1;
            words[i] = bits;
            count += __popc(bits);
        }
        return count;
    }

    // A dense block can require several pages. Keep the masks intact
    // and emit each offset on the unique page containing its index.
    __device__ __forceinline__ void scatter(unsigned short* offsets, U lane, U start, U base) const {
        U pos = start-base;
        #pragma unroll
        for (U i = 0; i < 8; ++i) {
            U bits = words[i];
            while (bits) {
                if (pos < page)
                    offsets[pos] = static_cast<unsigned short>((256*i+lane)*32 + __ffs(bits)-1);
                ++pos;
                bits &= bits-1;
            }
        }
    }
};
