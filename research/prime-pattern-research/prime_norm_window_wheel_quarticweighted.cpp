// Weighted CRT reconstruction and the immediate radix split, with no coefficient pass.
#include <cassert>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <initializer_list>

using U = uint64_t;
using I = __int128_t;
using Wide = __uint128_t;
constexpr I R = I(1) << 64;

#include "prime_norm_window_wheel_quarticfused.hpp"

struct Limbs { U lo, mid, hi; };
struct Fields {
    U p[3], k[3];
    Limbs multiple[4];
};

struct Input {
    U c[3];
    I correction, incoming;
    unsigned bits, scale, parity;
};

struct Output {
    Limbs coefficient;
    I digit, next;
    U image[3];
};

static I join(U lo, U higher) {
    return I(int64_t(higher))*R+lo;
}

template<int Count>
static Fields prepare(U p0, U p1, U p2) {
    Fields f = {{p0, p1, p2}, {}, {}};
    for (int i = 0; i < Count; ++i) {
        f.k[i] = (~f.p[i]) >> 33;
        assert(f.p[i] == U(-1)-(f.k[i] << 33));
        assert(f.k[i] > 0 && f.k[i] < (Count == 3 ? 12000 : 162000));
    }
    Wide pair = Wide(p0)*p1;
    Limbs product = {U(pair), U(pair >> 64), 0};
    if constexpr (Count == 3) {
        Wide low = Wide(product.lo)*p2;
        Wide high = Wide(product.mid)*p2+(low >> 64);
        product = {U(low), U(high), U(high >> 64)};
    }
    for (U i = 1; i <= Count; ++i) {
        Wide low = Wide(i)*product.lo;
        Wide middle = Wide(i)*product.mid+(low >> 64);
        f.multiple[i] = {U(low), U(middle), U(i*Wide(product.hi)+(middle >> 64))};
    }
    return f;
}

static Limbs triple(const Fields &f, const Input &v) {
    I s = I(v.c[0])+v.c[1]+v.c[2];
    I t = 0, u = 0;
    for (int i = 0; i < 3; ++i) {
        U a = f.k[(i+1)%3], b = f.k[(i+2)%3];
        t += I(a+b)*v.c[i];
        u += I(a*b)*v.c[i];
    }
    const Limbs &correction = f.multiple[U((s+(R >> 1)) >> 64)];
    I low = s+(t << 33)-correction.lo;
    I middle = (low >> 64)-2*s-(t << 33)+4*u-correction.mid;
    I high = (middle >> 64)+s-correction.hi;
    return {U(low), U(middle), U(high)};
}

static Limbs pair_lift(const Fields &f, const Input &v) {
    I s = I(v.c[0])+v.c[1];
    I t = I(f.k[1])*v.c[0]+I(f.k[0])*v.c[1];
    I low = -s-(t << 33);
    I upper = s+(low >> 64);
    const Limbs &q = f.multiple[1];
    bool over = upper > q.mid || (upper == q.mid && U(low) >= q.lo);
    unsigned rank = ((U(s)^v.parity)&1) ? 1 : 2*unsigned(over);
    const Limbs &correction = f.multiple[rank];
    low -= correction.lo;
    I middle = (low >> 64)+s-correction.mid;
    return {U(low), U(middle), U((middle >> 64)-correction.hi)};
}

template<int Count>
static Output evaluate(const Fields &f, const Input &in) {
    Limbs x = Count == 3 ? triple(f, in) : pair_lift(f, in);
    unsigned b = in.bits;
    I radix = I(1) << b;
    I upper, lower;
    if constexpr (Count == 3) {
        upper = I(int64_t(x.hi))*(I(1) << (128-b))+(x.mid >> (b-64));
        lower = I(x.lo)+R*(x.mid & ((U(1) << (b-64))-1));
    } else {
        upper = join(x.mid, x.hi)*(I(1) << (64-b))+(x.lo >> b);
        lower = x.lo & ((U(1) << b)-1);
    }
    I adjusted = (lower+in.correction)*in.scale+in.incoming;
    I local = (adjusted+(radix >> 1)) >> b;
    I digit = adjusted-local*radix;
    Output result = {x, digit, upper*in.scale+local, {}};
    for (int i = 0; i < Count; ++i) {
        I residue;
        if constexpr (Count == 3) {
            I high = digit >> 64;
            residue = I(U(digit))+high+(high*f.k[i])*(I(1) << 33);
            if (residue >= f.p[i]) residue -= f.p[i];
        } else {
            residue = digit;
        }
        if (residue < 0) residue += f.p[i];
        result.image[i] = U(residue);
    }
    return result;
}

template<int Count>
struct Sample {
    Fields fields;
    Input data[192/Count];
};

static Sample<2> two;
static Sample<3> three;

template<int Count>
static void check(Sample<Count> &sample, U p0, U p1, U p2, int length) {
    sample.fields = prepare<Count>(p0, p1, p2);
    for (int j = 0; j < length; ++j) {
        Input in{};
        U a, b, c, d;
        assert(std::scanf("%" SCNu64 " %" SCNu64 " %" SCNu64 " %u %u %u "
                          "%" SCNu64 " %" SCNu64 " %" SCNu64 " %" SCNu64,
                          &in.c[0], &in.c[1], &in.c[2], &in.bits, &in.scale, &in.parity,
                          &a, &b, &c, &d) == 10);
        in.correction = join(a, b);
        in.incoming = join(c, d);
        assert(Count == 3 ? in.bits >= 79 && in.bits <= 81 : in.bits >= 52 && in.bits <= 54);
        assert(in.scale == 1 || in.scale == 3 || in.scale == 6);
        if (j < 192/Count) sample.data[j] = in;
        Output out = evaluate<Count>(sample.fields, in);
        for (U word : {out.coefficient.lo, out.coefficient.mid, out.coefficient.hi,
                       U(out.digit), U(out.digit >> 64), U(out.next), U(out.next >> 64),
                       out.image[0], out.image[1], out.image[2]}) {
            std::printf("%" PRIu64 " ", word);
        }
        std::putchar('\n');
    }
}

template<int Count>
__attribute__((noinline)) static U work(const Sample<Count> &sample, int passes) {
    U checksum = 0;
    for (int j = 0; j < passes; ++j) {
        for (const Input &in : sample.data) {
            Output out = evaluate<Count>(sample.fields, in);
            checksum += U(out.next) ^ U(out.next >> 64);
            for (int i = 0; i < Count; ++i) checksum ^= out.image[i];
        }
    }
    return checksum;
}

static U now() {
    timespec ts;
    assert(clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) == 0);
    return U(ts.tv_sec)*1000000000+ts.tv_nsec;
}

template<bool Groups>
static void compare(const five::Sample &large) {
    constexpr int orders[6][3] = {{0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}};
    for (int trial = 0; trial <= 12; ++trial) {
        int passes = 1024+trial;
        U elapsed[3], checkword[3];
        for (int item : orders[(trial+5)%6]) {
            U start = now();
            if constexpr (Groups) {
                if (item == 0) checkword[item] = five::work<0>(large, passes);
                if (item == 1) checkword[item] = five::work<1>(large, passes);
                if (item == 2) checkword[item] = five::work<2>(large, passes);
            } else {
                if (item == 0) checkword[item] = work(two, passes);
                if (item == 1) checkword[item] = work(three, passes);
                if (item == 2) checkword[item] = five::work(large, passes);
            }
            elapsed[item] = now()-start;
        }
        if (trial) {
            std::printf("threeway %d", passes);
            for (U word : elapsed) std::printf(" %" PRIu64, word);
            for (U word : checkword) std::printf(" %" PRIu64, word);
            std::putchar('\n');
        }
    }
}

int main(int argc, char **argv) {
    int count, length;
    U a, b, c;
    five::Sample large{};
    bool groups = argc > 1 && std::strcmp(argv[1], "groups") == 0;
    bool loaded[6]{};
    while (std::scanf("%d %" SCNu64 " %" SCNu64 " %" SCNu64 " %d",
                      &count, &a, &b, &c, &length) == 5) {
        assert(count == 2 || count == 3 || count == 5);
        loaded[count] = true;
        if (count == 5) {
            five::check(large, {a, b, c, 0, 0}, length, groups);
            continue;
        }
        assert(length >= 192/count);
        if (count == 2) check(two, a, b, c, length);
        else check(three, a, b, c, length);
    }
    if (argc == 1) return 0;
    if (groups) {
        assert(loaded[5]);
        if (argc > 2) compare<true>(large);
        return 0;
    }
    if (loaded[5]) {
        assert(loaded[2] && loaded[3]);
        compare<false>(large);
        return 0;
    }
    for (int trial = 0; trial <= 12; ++trial) {
        int passes = 1024+trial;
        U elapsed[2], checkword[2];
        for (int i = 0; i < 2; ++i) {
            int item = (i+trial)&1;
            U start = now();
            checkword[item] = item ? work(three, passes) : work(two, passes);
            elapsed[item] = now()-start;
        }
        if (trial) std::printf("timing %d %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
                               passes, elapsed[0], elapsed[1], checkword[0], checkword[1]);
    }
}
