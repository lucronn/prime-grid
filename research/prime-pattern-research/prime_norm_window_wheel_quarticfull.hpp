#pragma once

#include <chrono>
#include <cstdint>
#include <vector>

struct StageTimes {
    double setup = 0;
    double project = 0;
    double transform = 0;
    double interpolate = 0;
};

struct Stopwatch {
    using Clock = std::chrono::steady_clock;
    Clock::time_point start = Clock::now();

    double lap() {
        auto now = Clock::now();
        double value = std::chrono::duration<double>(now-start).count();
        start = now;
        return value;
    }
};

using FieldSquare = uint64_t(const std::vector<int64_t>&, std::vector<uint64_t>&, StageTimes&);

namespace negative0 { FieldSquare apply; }
namespace negative1 { FieldSquare apply; }
namespace positive0 { FieldSquare apply; }
namespace positive1 { FieldSquare apply; }
