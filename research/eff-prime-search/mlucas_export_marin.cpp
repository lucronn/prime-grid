// Encode a canonical unsigned big-endian LL residue for stock PrMers -llunsafe.
// Also decode the live and verified residues of stock eight-register Marin tests.
#include <algorithm>
#include <array>
#include <bit>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>
#include <zlib.h>
#include "marin/ibdwt.h"
#include "marin/file.h"

namespace fs = std::filesystem;
using Bytes = std::vector<unsigned char>;
static_assert(std::endian::native == std::endian::little);
static_assert(sizeof(double) == 8);

struct Layout {
    uint32 p, iteration;
    size_t n;
    uint64 root;
    Layout(uint32 exponent, uint32 i, bool prp = false) : p(exponent), iteration(i), n(ibdwt::transform_size(p)) {
        if (p < 3 || !(p & 1) || i > (prp ? p : p - 2) || n == 0 || n > p || (p + uint64(n) - 1) / n > 30 ||
            ((MOD_P - 1) / 192) % n != 0) throw std::runtime_error("unsupported exponent, iteration or transform");
        root = mod_pow(554, (MOD_P - 1) / 192 / n);
        if (mod_pow(root, n) != 2) throw std::runtime_error("invalid Marin weight root");
    }
    uint64 bit(size_t k) const { return (uint64(p) * k + n - 1) / n; }
    size_t register_bytes() const { return n * sizeof(uint64); }
    size_t file_bytes() const { return 28 + 8 * register_bytes() + 4; }
};

static Bytes canonical_input(const fs::path &path, const Layout &l) {
    const size_t width = (uint64(l.p) + 7) / 8;
    if (fs::file_size(path) != width) throw std::runtime_error("wrong canonical payload length");
    Bytes bytes(width);
    std::ifstream in(path, std::ios::binary);
    if (!in.read(reinterpret_cast<char *>(bytes.data()), width)) throw std::runtime_error("short canonical read");
    const unsigned top_mask = (1u << ((l.p - 1) % 8 + 1)) - 1;
    if (bytes.front() > top_mask || (bytes.front() == top_mask &&
        std::all_of(bytes.begin() + 1, bytes.end(), [](unsigned char c) { return c == 255; })))
        throw std::runtime_error("noncanonical residue");
    std::reverse(bytes.begin(), bytes.end());
    bytes.resize(width + sizeof(uint64), 0);
    return bytes;
}

static uint64 digit(const Bytes &little, uint64 bit, uint64 width) {
    uint64 word;
    std::memcpy(&word, little.data() + bit / 8, sizeof(word));
    return (word >> (bit % 8)) & ((uint64(1) << width) - 1);
}

static std::array<unsigned char,28> header(const Layout &l) {
    std::array<unsigned char,28> bytes{};
    std::array<uint32,5> fields{2, l.p, 2, 1, l.iteration};
    std::memcpy(bytes.data(), fields.data(), sizeof(fields)); // remaining 8 bytes are elapsed time 0.0
    return bytes;
}

constexpr size_t chunk_words = 1 << 16;

static void encode(FILE *out, const Layout &l, const Bytes &little) {
    uLong crc = 0;
    auto put = [&](const void *data, size_t len) {
        if (std::fwrite(data, 1, len, out) != len) throw std::runtime_error("checkpoint write failed");
        crc = crc32_z(crc, static_cast<const Bytef *>(data), len);
    };
    auto h = header(l);
    put(h.data(), h.size());
    std::vector<uint64> buf(chunk_words);
    const uint64 hstep = (l.n - l.p % l.n) % l.n;
    const uint64 advance = mod_pow(l.root, hstep), advance_wrap = mod_half(advance);
    uint64 phase = 0, weight = 1, bit = 0;
    for (size_t off = 0; off < l.n; off += buf.size()) {
        const size_t count = std::min(buf.size(), l.n - off);
        for (size_t j = 0; j < count; ++j) {
            const uint64 next = l.bit(off + j + 1);
            buf[j] = mod_mul(digit(little, bit, next - bit), weight);
            bit = next;
            phase += hstep;
            if (phase >= l.n) { phase -= l.n; weight = mod_mul(weight, advance_wrap); }
            else weight = mod_mul(weight, advance);
        }
        put(buf.data(), count * sizeof(uint64));
    }
    if (bit != l.p || weight != 1 || phase != 0) throw std::runtime_error("incomplete weighted digit cycle");
    const uint64 one = 1;
    put(&one, sizeof(one)); // R1=1. Resume reinitializes its transient registers.
    const size_t zeros = 7 * l.register_bytes() - sizeof(one);
    if (fseeko(out, static_cast<off_t>(zeros), SEEK_CUR) != 0) throw std::runtime_error("checkpoint seek failed");
    std::fill(buf.begin(), buf.end(), uint64(0));
    const size_t chunk = buf.size() * sizeof(uint64);
    for (size_t off = 0; off < zeros; off += chunk)
        crc = crc32_z(crc, reinterpret_cast<const Bytef *>(buf.data()), std::min(chunk, zeros - off));
    const uint32 footer = ~static_cast<uint32>(crc) ^ 0xa23777acu;
    if (std::fwrite(&footer, 1, sizeof(footer), out) != sizeof(footer) || std::fflush(out) || fsync(fileno(out)))
        throw std::runtime_error("could not commit checkpoint data");
}

static void verify(const fs::path &path, const Layout &l, const Bytes &little) {
    if (fs::file_size(path) != l.file_bytes()) throw std::runtime_error("wrong native checkpoint size");
    File f(path.string()); // upstream's actual file reader and trailer check
    auto actual = header(l), wanted = actual;
    if (!f.read(reinterpret_cast<char *>(actual.data()), actual.size()) || actual != wanted)
        throw std::runtime_error("unexpected stock checkpoint header");
    std::vector<uint64> buf(chunk_words);
    const uint64 delta = l.p % l.n, factor = mod_pow(l.root, delta), factor_wrap = mod_half(factor);
    uint64 remainder = 0, positive_weight = 1, bit = 0;
    for (size_t reg = 0; reg < 8; ++reg) {
        for (size_t off = 0; off < l.n; off += buf.size()) {
            const size_t count = std::min(buf.size(), l.n - off);
            if (!f.read(reinterpret_cast<char *>(buf.data()), count * sizeof(uint64)))
                throw std::runtime_error("short native register");
            if (reg != 0) {
                if (reg == 1 && off == 0) {
                    if (buf[0] != 1) throw std::runtime_error("invalid accumulator seed");
                    buf[0] = 0;
                }
                if (!std::all_of(buf.begin(), buf.begin() + count, [](uint64 x) { return x == 0; }))
                    throw std::runtime_error("unexpected scratch register data");
                continue;
            }
            for (size_t j = 0; j < count; ++j) {
                const size_t k = off + j;
                const uint64 inv = remainder == 0 ? 1 : mod_half(positive_weight);
                const uint64 next = l.bit(k + 1);
                if (buf[j] >= MOD_P || mod_mul(buf[j], inv) != digit(little, bit, next - bit))
                    throw std::runtime_error("native register disagrees with the full canonical input");
                if (k % 4093 == 0 && mod_mul(inv, mod_pow(l.root, (l.n - uint64(l.p) * k % l.n) % l.n)) != 1)
                    throw std::runtime_error("digit weight differs from upstream's direct formula");
                bit = next;
                remainder += delta;
                if (remainder >= l.n) { remainder -= l.n; positive_weight = mod_mul(positive_weight, factor_wrap); }
                else positive_weight = mod_mul(positive_weight, factor);
            }
        }
    }
    if (bit != l.p || !f.check_crc32()) throw std::runtime_error("native readback or upstream CRC failed");
}

static uint32 parse_u32(const char *s) {
    std::string text(s);
    if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos) throw std::runtime_error("invalid unsigned integer");
    auto value = std::stoull(text);
    if (value > UINT32_MAX) throw std::runtime_error("number exceeds stock uint32 header field");
    return static_cast<uint32>(value);
}

enum class Readout { classic_ll, doubling_ll, prp_live, prp_verified, prp_live_product, prp_verified_product };

static fs::path extract(const fs::path &path, uint32 p, const fs::path &directory, Readout readout) {
    File f(path.string());
    std::array<uint32,5> fields{};
    double elapsed = 0;
    if (!f.read(reinterpret_cast<char *>(fields.data()), sizeof(fields)) ||
        !f.read(reinterpret_cast<char *>(&elapsed), sizeof(elapsed)) || !std::isfinite(elapsed) || elapsed < 0 ||
        fields[1] != p)
        throw std::runtime_error("invalid Marin checkpoint header or exponent");
    const bool doubling = readout == Readout::doubling_ll;
    const bool product = readout == Readout::prp_live_product || readout == Readout::prp_verified_product;
    const bool verified = readout == Readout::prp_verified || readout == Readout::prp_verified_product;
    const bool prp = readout == Readout::prp_live || verified || product;
    const size_t selected_register = (verified ? 4u : 0u) + (product ? 1u : 0u);
    const uint32 step = doubling ? fields[3] : fields[4];
    const Layout l(p, step, prp);
    uint32 extra = 0, good = 0;
    if (doubling) {
        // LL-SAFE2 v3 stores backend, live step and last verified step before elapsed.
        if (fields[0] != 3 || fields[2] != 1 || fields[4] > step)
            throw std::runtime_error("expected a tagged LL-SAFE2 v3 Marin checkpoint");
    } else {
        if (fields[0] < 2 || fields[0] > 4 || fields[2] != (prp ? 1u : 2u) ||
            fields[3] != 1 || (prp && fields[0] != 4))
            throw std::runtime_error("checkpoint does not match the requested Marin mode");
        uint32 block = 0;
        if (fields[0] >= 3 && (!f.read(reinterpret_cast<char *>(&block), 4) || (block < 2 && !(fields[0] == 4 && block == 0))))
            throw std::runtime_error("invalid checkpoint block size");
        if (fields[0] >= 4 && (!f.read(reinterpret_cast<char *>(&good), 4) || good > step))
            throw std::runtime_error("invalid restore point");
        extra = (fields[0] - 2) * 4;
    }
    if (fs::file_size(path) != l.file_bytes() + extra)
        throw std::runtime_error("checkpoint length differs from the stock eight-register layout");

    std::vector<uint64> buf(chunk_words);
    std::vector<uint32> digits(l.n);
    const uint64 delta = l.p % l.n, factor = mod_pow(l.root, delta), factor_wrap = mod_half(factor);
    uint64 remainder = 0, positive_weight = 1, carry = 0;
    for (size_t reg = 0; reg < 8; ++reg) {
        for (size_t off = 0; off < l.n; off += buf.size()) {
            const size_t count = std::min(buf.size(), l.n - off);
            if (!f.read(reinterpret_cast<char *>(buf.data()), count * sizeof(uint64))) throw std::runtime_error("short checkpoint read");
            // PRP stores the live residue/product in R0/R1 and the verified pair in R4/R5.
            if (reg != selected_register) continue;
            for (size_t j = 0; j < count; ++j) {
                const size_t k = off + j;
                const uint64 inv = remainder == 0 ? 1 : mod_half(positive_weight);
                digits[k] = adc(mod_mul(buf[j], inv), static_cast<uint8>(l.bit(k + 1) - l.bit(k)), carry);
                remainder += delta;
                if (remainder >= l.n) { remainder -= l.n; positive_weight = mod_mul(positive_weight, factor_wrap); }
                else positive_weight = mod_mul(positive_weight, factor);
            }
        }
    }
    if (!f.check_crc32()) throw std::runtime_error("stock checkpoint CRC failed");
    while (carry != 0) {
        for (size_t k = 0; k < l.n && carry != 0; ++k)
            digits[k] = adc(digits[k], static_cast<uint8>(l.bit(k + 1) - l.bit(k)), carry);
    }
    const size_t width = (uint64(l.p) + 7) / 8;
    Bytes bytes(width + sizeof(uint64), 0);
    bool all_ones = true;
    for (size_t k = 0; k < l.n; ++k) {
        const auto bit = l.bit(k), w = l.bit(k + 1) - bit;
        uint64 word;
        std::memcpy(&word, bytes.data() + bit / 8, sizeof(word));
        word |= uint64(digits[k]) << (bit % 8);
        std::memcpy(bytes.data() + bit / 8, &word, sizeof(word));
        if (digits[k] != (uint64(1) << w) - 1) all_ones = false;
    }
    bytes.resize(width);
    if (all_ones) std::fill(bytes.begin(), bytes.end(), 0);
    std::reverse(bytes.begin(), bytes.end());
    fs::create_directories(directory);
    uint32 residue_step = l.iteration;
    std::string prefix = "expected-";
    if (doubling) prefix = "llsafe2-";
    if (readout == Readout::prp_live) prefix = "prp-live-";
    if (readout == Readout::prp_live_product) prefix = "prp-live-product-";
    if (verified) {
        prefix = product ? "prp-verified-product-" : "prp-verified-";
        residue_step = good;
    }
    const fs::path target = directory / (prefix + std::to_string(residue_step) + ".bin");
    std::string temp = target.string() + ".stage.XXXXXX";
    const int fd = mkstemp(temp.data());
    if (fd < 0) throw std::runtime_error("cannot stage extracted residue");
    FILE *out = fdopen(fd, "wb");
    if (!out) { close(fd); unlink(temp.c_str()); throw std::runtime_error("cannot open output stream"); }
    const bool written = std::fwrite(bytes.data(), 1, bytes.size(), out) == bytes.size() && !std::fflush(out) && !fsync(fd);
    if (std::fclose(out) != 0 || !written) { unlink(temp.c_str()); throw std::runtime_error("cannot save extracted residue"); }
    if (link(temp.c_str(), target.c_str()) != 0) {
        const int err = errno;
        unlink(temp.c_str());
        if (err != EEXIST) throw std::runtime_error("cannot publish extracted residue");
        std::ifstream old(target, std::ios::binary);
        if (fs::file_size(target) != bytes.size()) throw std::runtime_error("existing residue length differs");
        for (size_t off = 0; off < bytes.size(); off += buf.size() * sizeof(uint64)) {
            const size_t len = std::min(buf.size() * sizeof(uint64), bytes.size() - off);
            if (!old.read(reinterpret_cast<char *>(buf.data()), len) || std::memcmp(buf.data(), bytes.data() + off, len))
                throw std::runtime_error("existing output has a different residue");
        }
    } else unlink(temp.c_str());
    std::cout << "p=" << p << " completed=" << residue_step << " stock_crc=verified ";
    return target;
}

int main(int argc, char **argv) {
    try {
        if (argc == 5) {
            const std::string mode = argv[1];
            Readout readout;
            if (mode == "extract") readout = Readout::classic_ll;
            else if (mode == "extract-llsafe2") readout = Readout::doubling_ll;
            else if (mode == "extract-prp") readout = Readout::prp_live;
            else if (mode == "extract-prp-verified") readout = Readout::prp_verified;
            else if (mode == "extract-prp-live-product") readout = Readout::prp_live_product;
            else if (mode == "extract-prp-verified-product") readout = Readout::prp_verified_product;
            else throw std::runtime_error("unknown checkpoint extraction mode");
            const auto output = extract(argv[3], parse_u32(argv[2]), argv[4], readout);
            std::cout << output.string() << '\n';
            return 0;
        }
        if (argc != 6) throw std::runtime_error("usage: mlucas_export_marin create|verify EXPONENT ITERATION BIG_ENDIAN_PAYLOAD DIRECTORY");
        const std::string action(argv[1]);
        const Layout l(parse_u32(argv[2]), parse_u32(argv[3]));
        const Bytes little = canonical_input(argv[4], l);
        const fs::path target = fs::path(argv[5]) / ("llunsafe_m_" + std::to_string(l.p) + ".ckpt");
        if (action == "verify") verify(target, l, little);
        else if (action == "create") {
            fs::create_directories(target.parent_path());
            std::string temp = target.string() + ".stage.XXXXXX";
            const int fd = mkstemp(temp.data());
            if (fd < 0) throw std::runtime_error("cannot create staged checkpoint");
            FILE *out = fdopen(fd, "wb");
            if (!out) { close(fd); unlink(temp.c_str()); throw std::runtime_error("cannot open checkpoint stream"); }
            try {
                encode(out, l, little);
                if (std::fclose(out)) { out = nullptr; throw std::runtime_error("checkpoint close failed"); }
                out = nullptr;
                verify(temp, l, little);
                if (link(temp.c_str(), target.c_str())) throw std::runtime_error("checkpoint publication failed: " + std::string(std::strerror(errno)));
            } catch (...) { if (out) std::fclose(out); unlink(temp.c_str()); throw; }
            if (unlink(temp.c_str())) throw std::runtime_error("cannot unlink completed staging name");
        } else throw std::runtime_error("expected create or verify");
        std::cout << target.string() << " p=" << l.p << " completed=" << l.iteration << " words=" << l.n
                  << " registers=8 bytes=" << l.file_bytes() << " full_residue_and_stock_crc=verified\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
