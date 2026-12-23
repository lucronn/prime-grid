#pragma once
#include "quartet_radix.h"

// The first 29 exponent bits include the leading 1. Six following
// 64-bit blocks give proof steps 29 through 412, most significant bit first.
namespace quartet_schedule {
struct Prefix {
    uint32_t first;
    uint64_t blocks[6];
};

constexpr Prefix select(uint32_t odd) {
    switch (odd) {
    case 80621093u:  // rank 8
        return {0x1481FDC9u,
                {0xFB72C9A9CCA7AB8EULL, 0x0EF4C60309E9A797ULL, 0x55864F8EC8FF4E8AULL,
                 0xA9D2AB003B6EF7C5ULL, 0x2C4CEABA412504A5ULL, 0xC826EC7B138BD3E1ULL}};
    case 81669959u:  // rank 331
        return {0x15552E21u,
                {0x4719E18B71E8FA7CULL, 0xB760A80D5FA31268ULL, 0x30CF082042E0584FULL,
                 0xA9B86B9723C473BEULL, 0x11E3DD2C6C0EC906ULL, 0x2CD62AD2D79EE7B4ULL}};
    case 82057549u:  // rank 49
        return {0x1CF91992u,
                {0xC47F8088AD9146FEULL, 0x9AB6BB393D0F8907ULL, 0xCC9E1FA9A4782170ULL,
                 0x532335A900669783ULL, 0xAE318B0F06DDCD76ULL, 0x5CAC927242F7BE36ULL}};
    case 82375531u:  // rank 1366
        return {0x12ABAAABu,
                {0x5D7C24A7882F8BEEULL, 0xF7E46465D03A12CDULL, 0xB807E538C6B01615ULL,
                 0x6558301DEADDD358ULL, 0xD536A0CC4C14C833ULL, 0x5539AD0453210B83ULL}};
    case 82752047u:  // rank 1004
        return {0x11919134u,
                {0xE0D874BF02097B6BULL, 0x1987034DA7A69F93ULL, 0xB577DFE91D8E4E09ULL,
                 0xBA3F2E39C2A85873ULL, 0x6931AB381ECDCF0AULL, 0xF08066C896972342ULL}};
    case 82775777u:  // rank 224
        return {0x112B51F5u,
                {0x07A241EDD1B33781ULL, 0xD3393E68B17BEC8DULL, 0xC4CA4112C4D0C5DBULL,
                 0xC9207C321730E07CULL, 0x355D031FA5495684ULL, 0xA17D93CC16A56C2BULL}};
    case 82780523u:  // rank 109
        return {0x1065D700u,
                {0xD5D9A9D4EC9BF3C4ULL, 0x006105BE970CACC4ULL, 0x8CFAE3A05DF89BFDULL,
                 0x75A72B22176D5692ULL, 0x5F6EA671AA455A10ULL, 0x3C9DB77985039534ULL}};
    case 79200457u:  // rank 0
        return {0x14E6A47Du,
                {0x4FAF1377953153C3ULL, 0x069C664FE64E3E89ULL, 0xE391ACF0C7A6E660ULL,
                 0x7415837F0CEFB2FDULL, 0xB7CC020C651A8C4DULL, 0xA729FD3812A89370ULL}};
    default:
        return {};
    }
}

constexpr Prefix prefix = select(quartet_radix::D);
static_assert(prefix.first >> 28 == 1, "unverified proof prefix");
constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;
}
