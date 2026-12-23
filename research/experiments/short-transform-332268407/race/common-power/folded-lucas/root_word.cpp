// Rigorous nearest-template error bounds for independent noisy root signs.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using std::vector;
using Unit = uint64_t;
using Wide = __uint128_t;
constexpr Unit one = Unit{1} << 50;

// Round every nonnegative quantity up, including the weights of phase cells.
Unit product(Unit a, Unit b) {
    return (Wide(a) * b + one - 1) >> 50;
}

using Table = vector<vector<vector<Unit>>>;

// Mass[n][b] bounds the distribution of disagreements with a fixed reference
// word on n positions, b of which already disagree before the independent flips.
Table distributions(int calls, int accuracy, int cap, bool robust) {
    Table mass(calls+1);
    mass[0] = {{one}};
    const int mismatch_chance = robust ? 100 : accuracy;
    for (int n = 1; n <= calls; ++n) {
        for (int b = 0; b <= std::min(n,cap); ++b) {
            const auto &prev = mass[n-1][std::max(0,b-1)];
            int chance = b ? mismatch_chance : 100-accuracy;
            vector<Unit> next(n+1);
            for (int k = 0; k <= n; ++k) {
                Unit old = k == n ? 0 : prev[k] * (100-chance);
                Unit added = k == 0 ? 0 : prev[k-1] * chance;
                next[k] = (old + added + 99) / 100;
            }
            mass[n].push_back(std::move(next));
        }
    }
    return mass;
}

struct Penalties {
    vector<Unit> tail;
    Table rival;

    Penalties(int n, int accuracy, int cap, int limit, bool robust)
        : tail(cap+1), rival(cap+1, vector<vector<Unit>>(n+1, vector<Unit>(cap+1))) {
        const auto mass = distributions(n,accuracy,cap,robust);
        for (int e = 0; e <= cap; ++e) {
            for (int k = limit+1; k <= n; ++k) tail[e] += mass[n][e][k];
            for (int d = 0; d <= n; ++d) {
                for (int b = std::max(0,e-(n-d)); b <= std::min(e,d); ++b) {
                    const auto &different = mass[d][b];
                    const auto &same = mass[n-d][e-b];
                    Unit sum = 0, cumulative = 0;
                    int j = 0;
                    for (int k = std::min(d,limit); 2*k >= d; --k) {
                        while (j <= n-d && j <= limit-k) cumulative += same[j++];
                        Unit weight = product(different[k], std::min(one,cumulative));
                        sum += 2*k == d ? (weight+1)/2 : weight;
                    }
                    rival[e][d][b] = std::min(one,sum);
                }
            }
        }
    }
};

struct Cut {
    int numerator, denominator;
    bool operator<(Cut other) const {
        return numerator * other.denominator < other.numerator * denominator;
    }
};

template<int lanes>
struct Word {
    uint64_t bits[lanes] = {};

    Word(int calls, int numerator, int denominator) {
        for (int j = 1; j <= calls; ++j) {
            int negative = ((2LL*j*numerator + denominator) / (2LL*denominator)) % 2;
            bits[(j-1)/64] |= uint64_t(negative) << ((j-1)%64);
        }
    }
    int distance(const Word &other) const {
        int d = 0;
        for (int i = 0; i < lanes; ++i)
            d += __builtin_popcountll(bits[i] ^ other.bits[i]);
        return d;
    }
};

template<int lanes>
void bound(int n, int accuracy, int ratio, int radius, int limit, bool robust) {
    const int size = ratio*n;
    const int max_bad = std::min(24, n/8);
    const Penalties penalties(n, accuracy, max_bad, limit, robust);

    vector<Word<lanes>> templates;
    for (int j = 0; j < size; ++j) templates.emplace_back(n, 2*j+1, 2*size);
    vector<vector<uint16_t>> distance(size, vector<uint16_t>(size));
    for (int j = 0; j < size; ++j)
        for (int k = 0; k < j; ++k)
            distance[j][k] = distance[k][j] = templates[j].distance(templates[k]);

    vector<Cut> cuts = {{0,1}, {1,1}};
    for (int j = 1; j <= n; ++j)
        for (int i = 1; i < 2*j; i += 2) cuts.push_back({i,2*j});
    std::sort(cuts.begin(), cuts.end());
    Unit averaged_error = 0, discarded = 0, tail = 0;
    int cells = 0;
    for (size_t i = 1; i < cuts.size(); ++i) {
        auto [a,r] = cuts[i-1];
        auto [b,s] = cuts[i];
        int width = b*r-a*s;
        if (width == 0) continue;
        ++cells;
        Unit weight = (Wide(width)*one + r*s-1) / (r*s);
        // A center is safe only if the entire cell is within radius/n.
        int first = std::max(0, (2*size*b+s-1)/(2*s) - ratio*radius);
        int last = std::min(size-1, (2*size*a+r)/(2*r)-1 + ratio*radius);
        Word<lanes> truth(n, a*s+b*r, 2*r*s);
        int reference = -1;
        int mismatch = n+1;
        for (int j = first; j <= last; ++j) {
            int errors = truth.distance(templates[j]);
            if (errors < mismatch) {
                reference = j;
                mismatch = errors;
            }
        }
        if (mismatch > max_bad) {
            discarded += weight;
            averaged_error += weight;
            continue;
        }
        Unit error = penalties.tail[mismatch];
        tail += product(weight,error);
        const auto &penalty = penalties.rival[mismatch];
        const auto &distances = distance[reference];
        for (int j = 0; j < size; ++j) {
            if (j >= first && j <= last) continue;
            int d = distances[j];
            int against = (d + mismatch - truth.distance(templates[j])) / 2;
            error += penalty[d][against];
            if (error >= one) break;
        }
        averaged_error += product(weight, std::min(error, one));
    }
    std::cout << cells << " " << discarded << " " << tail << " "
              << std::min(one, averaged_error) << "\n";
}

int main(int argc, char **argv) {
    assert(argc == 6 || argc == 7);
    int n = std::atoi(argv[1]), accuracy = std::atoi(argv[2]);
    int ratio = std::atoi(argv[3]), radius = std::atoi(argv[4]);
    int limit = std::atoi(argv[5]);
    bool robust = argc == 7 && std::atoi(argv[6]) == 1;
    assert(1 <= n && n <= 768 && 50 <= accuracy && accuracy <= 100);
    assert(1 <= ratio && ratio <= 16 && 1 <= radius && radius <= n);
    assert(0 <= limit && limit <= n);
    if (n <= 128) bound<2>(n,accuracy,ratio,radius,limit,robust);
    else if (n <= 192) bound<3>(n,accuracy,ratio,radius,limit,robust);
    else if (n <= 256) bound<4>(n,accuracy,ratio,radius,limit,robust);
    else if (n <= 384) bound<6>(n,accuracy,ratio,radius,limit,robust);
    else if (n <= 512) bound<8>(n,accuracy,ratio,radius,limit,robust);
    else bound<12>(n,accuracy,ratio,radius,limit,robust);
}
