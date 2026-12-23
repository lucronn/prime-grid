#pragma once

#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

namespace live_io {

struct Snapshot {
    std::vector<uint32_t> residues;
    std::vector<uint8_t> parity;

    explicit Snapshot(size_t words, size_t length) : residues(words), parity(length) {}

    bool operator==(const Snapshot& other) const {
        return residues == other.residues && parity == other.parity;
    }
};

namespace detail {
using Stream = std::unique_ptr<std::FILE, decltype(&std::fclose)>;
using Header = std::array<uint64_t, 3>;

// Trial-local, native byte order. Bind both array lengths to the saved step.
inline Header header(uint32_t step, const Snapshot& state) {
    return {step, state.residues.size(), state.parity.size()};
}

inline void sync_close(Stream& file) {
    if (std::fflush(file.get()) || fsync(fileno(file.get())) || std::fclose(file.release()))
        throw std::runtime_error("checkpoint flush or close failed");
}
}  // namespace detail

inline void save(const char* path, uint32_t step, const Snapshot& state) {
    std::string target(path);
    const auto slash = target.rfind('/');
    const std::string parent = slash == std::string::npos ? "." : target.substr(0, slash+1);
    std::string stage = target+".tmp.XXXXXX";
    const int fd = mkstemp(stage.data());
    if (fd < 0) throw std::runtime_error("checkpoint staging failed");
    try {
        detail::Stream file(fdopen(fd, "wb"), std::fclose);
        if (!file) {
            close(fd);
            throw std::runtime_error("checkpoint stream failed");
        }
        auto write = [&](const void* data, size_t bytes) {
            if (bytes && std::fwrite(data, 1, bytes, file.get()) != bytes)
                throw std::runtime_error("checkpoint write failed");
        };
        const auto head = detail::header(step, state);
        write(head.data(), sizeof(head));
        write(state.residues.data(), state.residues.size()*sizeof(uint32_t));
        write(state.parity.data(), state.parity.size());
        detail::sync_close(file);
        if (std::rename(stage.c_str(), path)) throw std::runtime_error("checkpoint rename failed");
    } catch (...) {
        unlink(stage.c_str());
        throw;
    }
    // Only this boundary was replaced. Keep the other checkpoint for recovery.
    const int dir = open(parent.c_str(), O_RDONLY | O_DIRECTORY);
    if (dir < 0) throw std::runtime_error("checkpoint directory open failed");
    const int synced = fsync(dir);
    if (close(dir) || synced) throw std::runtime_error("checkpoint directory sync failed");
}

// The caller supplies separate scratch space. Only a successful load is usable.
inline bool load(const char* path, uint32_t step, const Snapshot& trusted, Snapshot& output) {
    if (&trusted == &output || trusted.residues.size() != output.residues.size() ||
        trusted.parity.size() != output.parity.size())
        throw std::runtime_error("checkpoint needs a separate, matching output buffer");
    detail::Stream file(std::fopen(path, "rb"), std::fclose);
    if (!file) {
        if (errno == ENOENT) return false;
        throw std::runtime_error("checkpoint open failed");
    }
    auto read = [&](void* data, size_t bytes) {
        return !bytes || std::fread(data, 1, bytes, file.get()) == bytes;
    };
    detail::Header head;
    const bool complete = read(head.data(), sizeof(head)) && head == detail::header(step, trusted)
        && read(output.residues.data(), output.residues.size()*sizeof(uint32_t))
        && read(output.parity.data(), output.parity.size()) && std::fgetc(file.get()) == EOF;
    if (std::ferror(file.get()) || std::fclose(file.release()))
        throw std::runtime_error("checkpoint read failed");
    return complete && output == trusted;
}

inline void damage(const char* path) {
    detail::Stream file(std::fopen(path, "r+b"), std::fclose);
    if (!file || std::fseek(file.get(), -1, SEEK_END))
        throw std::runtime_error("checkpoint damage seek failed");
    const int byte = std::fgetc(file.get());
    if (byte == EOF || std::fseek(file.get(), -1, SEEK_END) ||
        std::fputc(byte ^ 1, file.get()) == EOF)
        throw std::runtime_error("checkpoint damage write failed");
    detail::sync_close(file);
}

}  // namespace live_io
