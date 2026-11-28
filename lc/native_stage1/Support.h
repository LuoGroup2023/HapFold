#pragma once
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <openssl/sha.h>
#include <zlib.h>

namespace hybrid {
namespace fs = std::filesystem;
void require(bool condition, const std::string& message);
std::string quote(const std::string& value);
std::string read_text(const fs::path& path);
void atomic_write(const fs::path& path, const std::string& value);
void sync_file(const fs::path& path);
std::string sha256(const fs::path& path);
std::string digest(const std::string& value);
std::vector<std::string> fields(const std::string& line, char delimiter='\t');
std::string array(const std::vector<std::string>& values);
std::string canonical_path(const fs::path& path);
uint64_t integer(const std::string& text, const std::string& label);
struct Hash {
    SHA256_CTX context;
    Hash();
    void add(const std::string& value);
    std::string finish();
};
struct Read {
    std::string header, name, sequence, quality;
    std::string fastq() const;
};
class FastqReader {
    gzFile file_ = nullptr;
    std::string path_;
    std::string buffer_;
    size_t position_ = 0;
    bool line(std::string& value);
public:
    explicit FastqReader(const fs::path& path);
    ~FastqReader();
    FastqReader(const FastqReader&) = delete;
    bool next(Read& read);
};
void write_gz(gzFile file, const std::string& value);
}
