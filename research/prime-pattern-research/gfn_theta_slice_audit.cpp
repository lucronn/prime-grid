// Independent small logarithm and Fermat-quotient audit for edge witnesses.
#include <cassert>
#include <cstdint>
#include <cstdio>

using U = uint64_t;
using Wide = __uint128_t;
constexpr U L = U(1) << 22;
constexpr U center = U(1) << 44;
constexpr int size = 2766;
constexpr int capacity = 1024;
int xs[size], ys[size], periods, count_primes;
U primes[48], roots[capacity];
uint32_t pending[size*size];

bool prime(U value) {
    for (U d = 2; d*d <= value; ++d)
        if (value % d == 0) return false;
    return true;
}

U power(U base, U exponent, U modulus) {
    U result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = Wide(result)*base % modulus;
        base = Wide(base)*base % modulus;
    }
    return result;
}

void lists() {
    int nx = 0, ny = 0;
    for (int x = 409237; x <= 444557; x += 2)
        if (prime(x)) xs[nx++] = x;
    for (int y = 96509; y <= 104803; y += 2)
        if (y % 3) ys[ny++] = y;
    for (U p = 2*L+1; p < (U(1) << 32); p += 2*L)
        if (prime(p)) primes[count_primes++] = p;
    assert(nx == size && ny == size && count_primes == 44);
}

struct Offset {
    U k;
    int banned_x, banned_y;
};
Offset choices[512];
int count_choices;

void endpoints(int stride) {
    count_choices = 0;
    Wide low = Wide(center)*xs[0]*ys[0];
    Wide high = Wide(center)*xs[size-1]*ys[size-1];
    for (int edge = 0; edge < 4; ++edge) {
        int banned_x = edge == 0 ? 0 : edge == 1 ? size-1 : -1;
        int banned_y = edge == 2 ? 0 : edge == 3 ? size-1 : -1;
        U minimum = U(xs[banned_x == 0])*ys[banned_y == 0];
        U maximum = U(xs[size-1-(banned_x == size-1)])*ys[size-1-(banned_y == size-1)];
        U distance = 0;
        for (;;) {
            U step = (distance+1) << stride;
            U k = edge % 2 ? center+step : center-step;
            if (Wide(k)*minimum < low || Wide(k)*maximum > high) break;
            assert(count_choices < 512);
            choices[count_choices++] = {k, banned_x, banned_y};
            ++distance;
        }
        std::printf(" %llu", static_cast<unsigned long long>(distance));
    }
    std::printf(" offsets %d\n", count_choices);
}

void logarithms(U p) {
    periods = (p-1)/L;
    assert(periods <= capacity && periods % 2 == 0);
    for (U base = 2; ; ++base) {
        U generator = power(base, L, p), value = 1;
        int length = 0;
        do {
            roots[length++] = value;
            value = value*generator % p;
        } while (value != 1);
        if (length == periods) break;
    }
    assert(roots[periods/2] == p-1);
}

struct Key {
    int index;
    U quotient;
};

Key key(U value, U p) {
    U target = power(value, L, p);
    int j = 0;
    while (j < periods && roots[j] != target) ++j;
    assert(j < periods);
    U residue = power(value, p-1, p*p);
    assert(residue % p == 1);
    return {j, (residue-1)/p};
}

int location(int index) {
    if (index == 0) return 0;
    if (index == size-1) return 2;
    return 1;
}

bool direct(int i, int j, U p, U k) {
    U base = Wide(k)*xs[i]*ys[j] % (p*p);
    U value = power(base, L, p*p) + 1;
    return value % p == 0 && value != p*p;
}

// Two base-p digits suffice even when the square modulus exceeds 64 bits.
bool simple(Wide base, U p) {
    U low = base % p, high = base / p % p;
    for (U step = 1; step < L; step *= 2) {
        Wide square = Wide(low)*low;
        high = (2*Wide(low)*high + square/p) % p;
        low = square % p;
    }
    return low == p-1 && high != p-1;
}

void deepen(int length) {
    int used = 0, checked = 0;
    U residues[512];
    for (U p = (U(1) << 32)+1; p < (U(1) << 40) && length; p += 2*L) {
        if (power(3, (p-1)/2, p) != p-1 && power(5, (p-1)/2, p) != p-1
            && power(7, (p-1)/2, p) != p-1) continue;
        assert((p-1) % (2*L) == 0 && 4*L*L > p);
        for (int t = 0; t < count_choices; ++t)
            residues[t] = power(choices[t].k, L, p);
        int remaining = 0;
        for (int n = 0; n < length; ++n) {
            int i = pending[n] / size, j = pending[n] % size;
            U product = U(xs[i])*ys[j];
            U target = power(product, L, p);
            bool struck = false;
            for (int t = 0; t < count_choices; ++t) {
                if (choices[t].banned_x == i || choices[t].banned_y == j) continue;
                if (Wide(target)*residues[t] % p != p-1) continue;
                if (simple(Wide(product)*choices[t].k, p)) {
                    ++checked;
                    struck = true;
                    break;
                }
            }
            if (!struck) pending[remaining++] = pending[n];
        }
        ++used;
        length = remaining;
        if (!length) std::printf("Deep primes %d, last %llu, direct checks %d\n",
                                  used, static_cast<unsigned long long>(p), checked);
    }
    assert(!length);
}

struct Bucket {
    int first, other;
};
Bucket table[3][3][capacity];
Key left[size], right[size], shifts[512];

void prepare(U p, int height) {
    logarithms(p);
    for (int i = 0; i < height; ++i) left[i] = key(xs[i], p);
    for (int j = 0; j < size; ++j) right[j] = key(ys[j], p);
    for (int t = 0; t < count_choices; ++t) shifts[t] = key(choices[t].k, p);
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            auto &lane = table[a][b];
            for (int j = 0; j < periods; ++j) lane[j] = {-1, -1};
            for (int t = 0; t < count_choices; ++t) {
                auto choice = choices[t];
                if (choice.banned_x >= 0 && location(choice.banned_x) == a) continue;
                if (choice.banned_y >= 0 && location(choice.banned_y) == b) continue;
                int index = (periods + periods/2 - shifts[t].index) % periods;
                auto &entry = lane[index];
                if (entry.first < 0) entry.first = t;
                else if (shifts[entry.first].quotient != shifts[t].quotient) entry.other = t;
            }
        }
    }
}

void verify(int stride, int height) {
    std::printf("Stride %d limits", stride);
    endpoints(stride);
    int length = height*size, checks = 0;
    std::printf("Remaining");
    for (int stage = 0; stage < count_primes && length; ++stage) {
        U p = primes[stage];
        prepare(p, height);
        int remaining = 0;
        bool seen[3][3] = {};
        for (int n = 0; n < length; ++n) {
            int pair = stage == 0 ? n : pending[n];
            int i = pair / size, j = pair % size;
            int a = location(i), b = location(j);
            int index = left[i].index + right[j].index;
            if (index >= periods) index -= periods;
            auto bucket = table[a][b][index];
            int t = bucket.first;
            if (t >= 0 && (left[i].quotient + right[j].quotient + shifts[t].quotient) % p == 0)
                t = bucket.other;
            if (t < 0) {
                pending[remaining++] = pair;
            } else if (!seen[a][b]) {
                assert(direct(i, j, p, choices[t].k));
                assert(choices[t].banned_x != i && choices[t].banned_y != j);
                ++checks;
                seen[a][b] = true;
            }
        }
        length = remaining;
        std::printf(" %d", length);
    }
    std::printf("\nDirect positive checks %d\n", checks);
    if (stride == 23) {
        assert(length == 0);
        return;
    }
    assert(length > 0);
    int misses = 0, first_row = 0;
    for (int n = 0; n < length && pending[n] < size; ++n) {
        ++first_row;
        int i = pending[n] / size, j = pending[n] % size;
        for (int t = 0; t < count_choices; ++t) {
            if (choices[t].banned_x == i || choices[t].banned_y == j) continue;
            for (int h = 0; h < count_primes; ++h) {
                assert(!direct(i, j, primes[h], choices[t].k));
                ++misses;
            }
        }
    }
    assert(first_row == 6 && misses == 13200);
    std::printf("First uncovered y %d, direct negative checks %d\n", ys[pending[0]], misses);
    deepen(length);
}

int main() {
    lists();
    verify(23, size);
    verify(24, size);
}
