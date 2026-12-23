// Included by the staged middle benchmark after its common inputs and pair_only kernel.
// The independent integer rows may arrive at their two exchanges in either order.
static_assert(sizeof(integer::TileWord)*1088==17408);
static_assert(shared==16384+2*1088*sizeof(integer::TileWord));

template<bool Small>
__global__ void __launch_bounds__(768,1)
balanced(Images dst, Images src, Tables tables, int mode) {
    extern __shared__ __align__(16) unsigned char storage[];
    const int lane = threadIdx.x;
    if (lane<256) {
        if (mode&1)
            fp::single::row_single<Small>(dst.packed,src.packed,tables.small,
                                          reinterpret_cast<float*>(storage),blockIdx.x);
    } else if (mode&2) {
        const int part = (lane>>8)-1;
        const int field = 2*fp::field_index<Small>(blockIdx.y)+part;
        auto* scratch = reinterpret_cast<integer::TileWord*>(storage+16384+part*17408);
        integer::balanced_row<8>(dst.words,src.words,tables.ordinary,field,
                                 blockIdx.x,lane&255,scratch);
    }
}

// Three independent blocks for each row index. The hardware may admit another
// as soon as one finishes. Correctness does not depend on their issue order.
template<bool Small>
__global__ void __launch_bounds__(256,3)
pooled(Images dst, Images src, Tables tables) {
    __shared__ union {
        float packed[4096];
        integer::TileWord ordinary[1088];
    } scratch;
    const int row = blockIdx.x/3;
    const int role = blockIdx.x%3;
    if (role==0) {
        fp::single::row_single<Small>(dst.packed,src.packed,tables.small,scratch.packed,row);
    } else {
        const int field = 2*fp::field_index<Small>(blockIdx.y)+role-1;
        integer::integer_row(dst.words,src.words,tables.ordinary,field,row,
                             threadIdx.x,scratch.ordinary);
    }
}
