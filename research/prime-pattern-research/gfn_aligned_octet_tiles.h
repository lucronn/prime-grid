// Field-major references and extracted tiled expressions for all 32-lane contacts.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

using U = uint32_t;
constexpr int fields = 11, size = 1 << 21;
struct Grid { int x; };
INDEX_FUNCTIONS

int tiled(int field, int logical) {
    const int group = logical/32;
    const int line = (group%128*fields+field)*512+group/128;
    return line*32+logical%32;
}

// The mapping permutes whole aligned 128-byte lines, preserving sector offsets.
void lines() {
    std::vector<bool> seen(fields*size/32);
    for (int field=0; field<fields; ++field) {
        for (int i=0; i<size; i+=32) {
            const int j = tiled(field,i);
            assert(!seen.at(j/32) && j%32 == 0);
            seen[j/32] = true;
            for (int x=0; x<32; ++x) assert(tiled(field,i+x) == j+x);
        }
    }
}

template<bool Inverse>
void columns() {
    int checked = 0;
    for (int block=0; block<256; ++block) {
        const Grid blockIdx{block};
        for (int field=0; field<fields; ++field) {
            bool seen[2][8192] = {};
            for (int lane=0; lane<512; ++lane) {
                const int outer = column_lane(lane);
                COLUMN_ADDRESS
                const int reads[] = {READ_ADDRESS};
                const int writes[] = {WRITE_ADDRESS};
                const int swapped = lane ^ ((((lane>>4)^(lane>>8))&1)*272);
                for (int k=0; k<16; ++k) {
                    for (int out=0; out<=1; ++out) {
                        const int from = (Inverse == bool(out)) ? swapped : lane;
                        const int row = 32*k+from/16;
                        const int offset = row*16+lane%16;
                        assert(!seen[out][offset]);
                        seen[out][offset] = true;
                        const int logical = row*4096+16*block+lane%16;
                        const int expected = (!Inverse && !out) ? field*size+logical
                                                               : tiled(field,logical);
                        assert((out ? writes[k] : reads[k]) == expected);
                    }
                    ++checked;
                }
            }
        }
    }
    assert(checked == size*fields);
    std::printf("Column inverse %d, read/write pairs %d\n", int(Inverse), checked);
}

void middle() {
    bool visited[512] = {};
    int count = 0, unmapped = 0, masks = 0;
    for (int block=0; block<512; ++block) {
        const int physical = physical_row(block);
        assert(0 <= physical && physical < 512 && !visited[physical]);
        visited[physical] = true;
        const int row = row_start(physical);
        for (int field=0; field<fields; ++field) {
            bool seen[2][4096] = {};
            for (int lane=0; lane<256; ++lane) {
                MIDDLE_ADDRESS
                const int outer = lane ^ ((((lane>>3)^(lane>>5))&1)*40);
                for (int i=0; i<16; ++i) {
                    const int read = FORWARD_ADDRESS;
                    const int write = INVERSE_ADDRESS;
                    const int src = (i^(row%4*4))*256+outer;
                    const int dest = (i^(row%2*8))*256+outer;
                    assert(field_offset(i,forward_mask(row))+outer == src);
                    assert(field_offset(i,inverse_mask(row))+outer == dest);
                    assert(read == tiled(field,physical*4096+src));
                    assert(write == tiled(field,physical*4096+dest));
                    assert(!seen[0][src] && !seen[1][dest]);
                    seen[0][src] = seen[1][dest] = true;
                    unmapped += read != tiled(field,physical*4096+src-outer+lane);
                    masks += read != write;
                    ++count;
                }
            }
        }
    }
    assert(count == fields*size && unmapped == count/2 && masks == 3*count/4);
    std::printf("Middle pairs, wrong lane, wrong mask %d %d %d\n", count, unmapped, masks);
}

void last_carry() {
    constexpr int payload = 254;
    constexpr int blocks = (size+payload-1)/payload;
    static_assert(blocks == 8257);
    int writes = 0, reads = 0, bad = 0;
    for (int block=0; block<blocks; ++block) {
        for (int lane=0; lane<256; ++lane) {
            const int logical = block*payload+lane-2;
            const U i = U(logical)&(size-1);
            EXIT_ADDRESS
            for (int f=0; f<fields; ++f) {
                const int expected = tiled(f,(logical+size)%size);
                const int actual = int(tile*fields*span+f*span+local);
                assert(expected == actual);
                bad += int(tile*fields*span+f*size+local) != expected;
                ++reads;
            }
            if (lane >= 2 && logical < size) {
                assert(int(i) == writes);
                ++writes;
            }
        }
    }
    assert(writes == size && reads == blocks*256*fields && bad == reads/fields*(fields-1));
    std::printf("Carry reads, emitted positions, wrong field stride %d %d %d\n", reads, writes, bad);
}

int main() {
    lines();
    columns<false>();
    middle();
    columns<true>();
    last_carry();
}
