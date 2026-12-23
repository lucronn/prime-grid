// Pack the resident boundary's two byte matrices and the inner scalar roots.
#pragma once
#include "gfn_discovery_byte_fan.cuh"

namespace fan {
struct Slot {
    Panel panel[2];
    Compact roots;
};
constexpr int slot_start = 17488;
constexpr int slot_bytes = slot_start * sizeof(Root);
constexpr int slot_vectors = sizeof(Slot) / 16;
static_assert(sizeof(Slot)==6368 && alignof(Slot)==32 && slot_vectors==398);
static_assert(offsetof(Slot,roots)==1984 && offsetof(Bank,first)==0);
static_assert(slot_start>folded_transform::detail::unit_slot && slot_bytes%128==0);
static_assert(slot_bytes+sizeof(Slot)<=offsetof(Bank,twins));
static_assert(alignof(Bank)>=16 && sizeof(Bank)%128==0);

struct Matrix {
    U q, unit, shift;
    U words[6][32];
};
#include "gfn_discovery_byte_panels.inc"

inline void pack(Bank& bank, int field) {
    Slot slot;
    // Include the padding in the reproducible root image compared by the trial.
    memset(&slot,0,sizeof(slot));
    memcpy(slot.roots.first,bank.first,sizeof(slot.roots.first));
    memcpy(slot.roots.twins,bank.twins,sizeof(slot.roots.twins));
    for (int dir=0; dir<2; ++dir) {
        const auto& matrix = matrices[field][dir];
        auto& panel = slot.panel[dir];
        panel.unit = parity_oriented::encode(matrix.unit,matrix.q);
        panel.shift = matrix.shift;
        for (int lane=0; lane<32; ++lane) {
            for (int i=0; i<4; ++i) panel.head[lane].word[i] = matrix.words[i][lane];
            for (int i=0; i<2; ++i) panel.tail[lane].word[i] = matrix.words[i+4][lane];
        }
    }
    complete_panel<false>(slot.panel[0],slot.roots);
    complete_panel<true>(slot.panel[1],slot.roots);
    auto* bytes = reinterpret_cast<unsigned char*>(&bank);
    memcpy(bytes+slot_bytes,&slot,sizeof(slot));
}

inline std::vector<Bank> roots() {
    auto table = folded_transform::roots();
    for (int field=0; field<folded_transform::fields; ++field)
        pack(table[field],field);
    return table;
}

#if defined(__CUDACC__) || defined(__CUDA__)
__host__ __device__ __forceinline__
#else
inline
#endif
void copy_vector(Slot& slot, const Bank& bank, int vector) {
    // Access object representations so the packed slot never aliases a Root.
    auto* dest = reinterpret_cast<unsigned char*>(&slot)+16*vector;
    auto* src = reinterpret_cast<const unsigned char*>(&bank)+slot_bytes+16*vector;
#if defined(__CUDA_ARCH__)
    // Both base addresses and offsets are 16-byte aligned. Keep one
    // transaction per lane even when the compiler splits a 16-byte memcpy.
    asm volatile(
        "{\n\t"
        ".reg .b64 from_global, to_shared, lo, hi;\n\t"
        "cvta.to.global.u64 from_global, %0;\n\t"
        "cvta.to.shared.u64 to_shared, %1;\n\t"
        "ld.global.v2.u64 {lo,hi}, [from_global];\n\t"
        "st.shared.v2.u64 [to_shared], {lo,hi};\n\t"
        "}"
        :: "l"(src), "l"(dest) : "memory");
#else
    memcpy(dest,src,16);
#endif
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Inverse>
__device__ __forceinline__ void outer(U* data, Quad* scratch, const Panel* panel, int lane, S q) {
    const Frame x = read<Inverse>(data,scratch,panel,lane,q);
    const Coefficients weights{panel->head[lane%32],panel->tail[lane%32]};
    const Frame y = evaluate<Inverse>(&x,lane&3,&weights,panel->unit,q);
    write<Inverse>(data,scratch,panel,lane,q,y);
}
#endif
} // namespace fan
