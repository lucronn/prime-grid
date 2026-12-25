// Necessary divisibility constraints for a homogeneous second destination.
#pragma once
#define PELL_JOIN_LIBRARY
#include "gfn_family_four_sign_pell24_output_join.cpp"

namespace {
using Scale = std::array<I,5>;

Scale cleared(const Field& field) {
    const int p = fields[field.index], head = t[field.pivot];
    I common = 1;
    for (int i : field.slots) {
        I den = t[i]-p;
        common = std::lcm(common,den/std::gcd(den,t[i]-head));
    }
    Scale factors{};
    for (int i = 0; i < 5; ++i) {
        int value = t[field.slots[i]];
        factors[i] = common*(value-head)/(value-p);
        assert(std::abs(factors[i]) <= 28430208);
    }
    return factors;
}

// Write C_i for column i of the two rational equations after clearing
// denominators. Let g_i be the gcd of minors not using i and g the gcd
// of all minors. Taking det(C_j, sum C_k lambda_k) for all j != i
// proves that g_i divides lambda_i*g. If g_i = 0 and g != 0, one
// minor through i forces lambda_i = 0.
std::set<Row> demands(const Field& field, const std::vector<Pattern>& table) {
    Scale factors = cleared(field);
    std::set<Row> all;
    for (const auto& entry : table) for (const auto& b : entry.seconds) {
        const auto& a = entry.first;
        Scale omitted{};
        I g = 0;
        for (int i = 0; i < 5; ++i) for (int j = 0; j < i; ++j) {
            int d = a[i]*b[j]-a[j]*b[i];
            assert(std::abs(d) <= 250);
            I minor = d*factors[i]*factors[j];
            if (!minor) continue;
            g = std::gcd(g,minor);
            for (int k = 0; k < 5; ++k)
                if (k != i && k != j) omitted[k] = std::gcd(omitted[k],minor);
        }
        assert(g);
        Row step{};
        int room = limit-1;
        for (int i = 0; i < 5; ++i) {
            I required = omitted[i]/g;
            if (!required || required > room) {
                room = -1;
                break;
            }
            step[i] = int(required);
            room -= step[i];
        }
        if (room >= 0) all.insert(step);
    }
    // A componentwise divisor sorts earlier in lexicographic order.
    std::set<Row> minimal;
    for (const Row& row : all) {
        bool covered = false;
        for (const Row& prev : minimal) {
            int i = 0;
            while (i < 5 && row[i]%prev[i] == 0) ++i;
            if (i == 5) {
                covered = true;
                break;
            }
        }
        if (!covered) minimal.insert(row);
    }
    return minimal;
}

struct Marked {
    Field field;
    Field direct;
    std::array<std::array<U,limit+1>,5> flags{};
    I tested = 0, passed = 0, matched = 0;

    Marked(int f, int h, const std::vector<Pattern>& table)
        : field(f,h,h,false), direct(f,h,h,true) {
        auto choices = demands(field,table);
        assert(choices.size() >= 8 && choices.size() <= 31);
        // An unknown coordinate is zero. Every step divides it.
        U bit = 1;
        for (const Row& step : choices) {
            for (int i = 0; i < 5; ++i)
                for (int x = 0; x < limit; x += step[i]) flags[i][x] |= bit;
            bit <<= 1;
        }
    }

    bool possible(const Vector& row) const {
        U live = ~U(0);
        for (int i = 0; i < 5; ++i) live &= flags[i][row[field.slots[i]]];
        return live != 0;
    }
};
} // namespace
