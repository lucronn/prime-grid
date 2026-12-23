// Checked base-3 segments of M332268407, using PRPLL for the arithmetic.
#include "Args.h"
#include "Gpu.h"
#include "TrigBufCache.h"

#include <algorithm>
#include <bit>
#include <charconv>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>

namespace {
constexpr unsigned exponent = 332268407;
constexpr unsigned block = 64, phase = exponent % block, interval = 2048;
constexpr unsigned origin = 15479, firstProof = (exponent + 127) / 128;
constexpr size_t wordCount = (exponent + 31) / 32, bytes = (exponent + 7) / 8;
using Clock = std::chrono::steady_clock;
static_assert(std::endian::native == std::endian::little && phase == 55);

unsigned number(std::string_view s) {
    unsigned value = 0;
    const auto end = s.data() + s.size();
    const auto result = std::from_chars(s.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("invalid count");
    return value;
}

void validate(const Words& words) {
    constexpr u32 top = (1u << (exponent % 32)) - 1;
    if (words.size() != wordCount || words.back() > top ||
        std::all_of(words.begin(), words.end(), [](u32 w) { return w == 0; }) ||
        (words.back() == top && std::all_of(words.begin(), words.end() - 1,
                                             [](u32 w) { return w == UINT32_MAX; })))
        throw std::runtime_error("noncanonical or zero register");
}

Words loadValue(const fs::path& name) {
    Words words(wordCount);
    auto* data = reinterpret_cast<char*>(words.data());
    std::ifstream file(name, std::ios::binary);
    if (fs::file_size(name) != bytes || !file.read(data, bytes))
        throw std::runtime_error("failed to read " + name.string());
    std::reverse(data, data + bytes);
    validate(words);
    return words;
}

void saveValue(const fs::path& name, Words& words) {
    if (fs::exists(name)) {
        if (loadValue(name) != words) throw std::runtime_error("existing endpoint differs");
        return;
    }
    auto* data = reinterpret_cast<char*>(words.data());
    std::reverse(data, data + bytes);
    const fs::path partial = name.string() + ".pending";
    std::ofstream file(partial, std::ios::binary);
    file.write(data, bytes);
    file.close();
    if (!file) throw std::runtime_error("failed to save register");
    fs::rename(partial, name);
}

void expect(const Words& seen, const Words& expected, const char* label) {
    if (seen != expected) throw std::runtime_error(std::string("mismatch in ") + label);
    std::printf("PASS %s\n", label);
}
} // namespace

