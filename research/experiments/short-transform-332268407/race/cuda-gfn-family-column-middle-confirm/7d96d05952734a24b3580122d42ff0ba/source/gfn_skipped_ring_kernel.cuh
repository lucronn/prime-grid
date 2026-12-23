#pragma once
#include "gfn_family_column_link.cuh"
namespace folded_ring {
constexpr int epochs = 142;
constexpr int words_per_block = 152;
constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
static_assert(blocks==40 && block_threads==1024 && shared_bytes==65536);
static_assert(sizeof(Bank)==2831232 && sizeof(CarryStorage)==12736);
static_assert(fields==11 && width==32 && plane==16384 && tiles==128);

}
