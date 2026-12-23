// The two end positions of each 33-word row exchange roles on every tile.
struct CarryStorage {
    static constexpr int entries = threads+warps;
    S words[5][entries];
    U bits[entries];
    S edge[warps];
};

union Storage {
    S column[8192];
    CarryStorage carry;
};
static_assert(sizeof(CarryStorage) == 12736 && sizeof(Storage) == 32768);

__device__ __forceinline__ void save(CarryStorage& a, int slot, const Residues& x) {
    #pragma unroll
    for (int j=0; j<5; ++j) a.words[j][slot] = x.p[j];
    a.bits[slot] = x.parity;
}

__device__ __forceinline__ Residues load(const CarryStorage& a, int slot) {
    Residues x;
    #pragma unroll
    for (int j=0; j<5; ++j) x.p[j] = a.words[j][slot];
    x.parity = a.bits[slot];
    return x;
}

template<int A>
__device__ __forceinline__ void initialize(const U* work, const uint16_t* draws,
                                          CarryStorage& a, int first_row, const uint8_t* parity) {
    const int lane = threadIdx.x;
    if (lane < width) {
        const int warp = lane/2;
        const U index = (U((first_row+warp)*pitch)-2+(lane&1))&(length-1);
        Lift x;
        dither_carry::lift_at<true,A>(work,parity,length,index,x,index);
        // Slot zero holds the last projection. Slot one is free after bootstrap.
        save(a,33*warp+1-(lane&1),x.current);
        __syncwarp(0xffffffffu);
        if (lane&1) {
            const Residues prior = load(a,33*warp+1);
            a.edge[warp] = dither_carry::correction<true,A>(x,prior,index,draws[index]);
        }
    }
    __syncthreads();
}

template<int A>
__device__ __forceinline__ void advance(U* work, U* current, const uint16_t* draws,
                                       CarryStorage& a, int first_row, int tile,
                                       const uint8_t* parity, uint8_t* next, S& edge) {
    const int lane = threadIdx.x;
    const int warp = lane/width;
    const int col = lane%width;
    const int row = first_row+warp;
    const int local = row*width+col;
    const int index = row*pitch+tile*width+col;
    const int base = lane+warp;
    const int swap = (tile&1)*width;
    const int out = base+1-(col==31 ? swap : 0);
    const int prior = base+(col==0 ? swap : 0);
    const bool held = tile == tiles-1;
    Lift x;
    dither_carry::lift_at<true,A>(held ? work : current,parity,
                                 held ? length : plane,held ? index : local,x,index);
    save(a,out,x.current);
    __syncwarp(0xffffffffu);
    const S h = dither_carry::correction<true,A>(x,load(a,prior),index,draws[index]);
    const S previous = __shfl_sync(0xffffffffu,col == 31 ? edge : h,(col+31)&31);
    edge = h;
    dither_carry::emit_at<true,A>(x,h,previous,current,next,plane,index,local);
}
