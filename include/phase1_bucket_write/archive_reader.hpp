#pragma once

// Streaming reader for pangenome collection archives: a tar of PLAIN
// (uncompressed) FASTA files compressed in ONE zstd pass with long-range
// matching, as produced by fulgor's scripts/zenodo-benchmark tooling
// (make_pangenome_tar.py | zstd --long=31). Layout, in order:
//
//   MANIFEST.txt     genome basenames, one per line, in the canonical
//                    collection order. Member i of the manifest is color i,
//                    so the manifest is REQUIRED and must come first: it
//                    gives num_colors and the color<->name mapping before
//                    any genome is decoded (no second pass over the data).
//   <genome FASTAs>  plain FASTA, one member per genome, in manifest order.
//   SHA256SUMS.txt   per-genome checksums (skipped here).
//
// WHY one jointly-compressed archive instead of a list of individually
// gzipped files (the -i mode): two measured bottlenecks of bucket-write on
// large collections disappear.
//   1. I/O shape: 100k-file collections read at ~tens of MB/s aggregate
//      because the cost is per-file open/read latency on networked storage,
//      not decompression. One archive is a single sequential stream, and
//      joint long-range compression makes it ~10x smaller than the sum of
//      the per-genome gzips.
//   2. Decode speed: zstd decompresses several times faster than zlib, and
//      ONE decoder thread (~1 GB/s) outruns what the ingest workers consume,
//      so decompression stops being a per-worker cost altogether (see
//      ingest_archive_bucketed in bucket_ingester.hpp).
//
// Decompression state is one ZSTD_DCtx with windowLogMax = 31 (the archives
// are written with --long=31, i.e. a 2 GiB match window): ~2 GiB of decoder
// RAM, accounted as a flat add-on in the bucket-write RAM model.
//
// The tar parser understands what python tarfile emits for these archives
// (PAX_FORMAT): ustar headers, pax 'x' extended headers (path/size
// overrides), GNU 'L' long names, and base-256 size fields. It is a
// deliberately minimal reader for THIS format, not a general tar extractor.

#ifdef CDBG_WITH_ZSTD

#include <zstd.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace cdbg {

struct tar_zst_reader {
    explicit tar_zst_reader(std::string const& path) : m_path(path) {
        m_file = std::fopen(path.c_str(), "rb");
        if (!m_file) throw std::runtime_error("cannot open archive: " + path);
        if (std::fseek(m_file, 0, SEEK_END) == 0) {
            long sz = std::ftell(m_file);
            m_compressed_total = sz > 0 ? (uint64_t)sz : 0;
            std::fseek(m_file, 0, SEEK_SET);
        }
        m_dctx = ZSTD_createDCtx();
        if (!m_dctx) {
            std::fclose(m_file);
            throw std::runtime_error("ZSTD_createDCtx failed");
        }
        // The zenodo-benchmark archives are compressed with --long=31 (2 GiB
        // long-range window). Without raising the cap, decompression refuses
        // such frames with "Frame requires too much memory for decoding".
        size_t rc = ZSTD_DCtx_setParameter(m_dctx, ZSTD_d_windowLogMax, 31);
        if (ZSTD_isError(rc)) {
            ZSTD_freeDCtx(m_dctx);
            std::fclose(m_file);
            throw std::runtime_error("ZSTD_DCtx_setParameter(windowLogMax=31): " +
                                     std::string(ZSTD_getErrorName(rc)));
        }
        m_in_buf.resize(ZSTD_DStreamInSize());
        m_out_buf.resize(ZSTD_DStreamOutSize());
        m_in = {m_in_buf.data(), 0, 0};
    }

    ~tar_zst_reader() {
        if (m_dctx) ZSTD_freeDCtx(m_dctx);
        if (m_file) std::fclose(m_file);
    }

    tar_zst_reader(tar_zst_reader const&) = delete;
    tar_zst_reader& operator=(tar_zst_reader const&) = delete;

    // Next REGULAR file member: fills `name` (full member path as stored) and
    // `data` (member bytes, exactly header-declared size). Directories and
    // other member types are skipped internally. Returns false at the end of
    // the archive. Throws on a malformed/truncated archive or decode error.
    bool next_member(std::string& name, std::vector<char>& data) {
        std::string longname;   // pending GNU 'L' override
        std::string pax_path;   // pending pax 'x' path override
        uint64_t pax_size = 0;  // pending pax 'x' size override
        bool pax_has_size = false;

        unsigned char hdr[TAR_BLOCK];
        for (;;) {
            size_t got = read_stream_(hdr, TAR_BLOCK);
            if (got == 0) return false;  // clean EOF (some writers omit the zero blocks)
            if (got < TAR_BLOCK) throw malformed_("truncated tar header");
            if (is_zero_block_(hdr)) {
                // End-of-archive marker (two zero blocks). Drain the rest so
                // compressed_consumed() reaches the total, then stop.
                while (read_stream_(hdr, TAR_BLOCK) == TAR_BLOCK) {}
                return false;
            }

            uint64_t size = parse_size_(hdr + 124, 12);
            char const typeflag = (char)hdr[156];

            switch (typeflag) {
                case 'x':  // pax extended header for the NEXT member
                case 'g':  // pax global header: parsed, applied the same way
                    parse_pax_(size, pax_path, pax_size, pax_has_size);
                    continue;
                case 'L': {  // GNU long name: data block holds the next member's name
                    std::vector<char> buf;
                    read_member_data_(size, buf);
                    longname.assign(buf.data(), buf.size());
                    while (!longname.empty() and longname.back() == '\0') longname.pop_back();
                    continue;
                }
                case 'K': {  // GNU long link name: irrelevant here, skip its data
                    std::vector<char> buf;
                    read_member_data_(size, buf);
                    continue;
                }
                case '0':
                case '\0': {  // regular file
                    if (pax_has_size) size = pax_size;
                    read_member_data_(size, data);
                    if (!pax_path.empty()) {
                        name = pax_path;
                    } else if (!longname.empty()) {
                        name = longname;
                    } else {
                        name = header_name_(hdr);
                    }
                    return true;
                }
                default: {  // directory, symlink, ...: skip header-declared data
                    std::vector<char> buf;
                    read_member_data_(size, buf);
                    longname.clear();
                    pax_path.clear();
                    pax_has_size = false;
                    continue;
                }
            }
        }
    }

    // Compressed bytes consumed so far / in total (drives the progress bar).
    uint64_t compressed_consumed() const { return m_compressed_read - (m_in.size - m_in.pos); }
    uint64_t compressed_total() const { return m_compressed_total; }

private:
    static constexpr size_t TAR_BLOCK = 512;

    std::runtime_error malformed_(std::string const& what) const {
        return std::runtime_error("malformed archive " + m_path + ": " + what);
    }

    // Pull exactly `n` decompressed bytes into dst, or fewer iff the stream
    // ends. Returns the number of bytes delivered.
    size_t read_stream_(void* dst, size_t n) {
        char* out = (char*)dst;
        size_t filled = 0;
        while (filled < n) {
            if (m_out_read < m_out_filled) {
                size_t take = std::min(n - filled, m_out_filled - m_out_read);
                std::memcpy(out + filled, m_out_buf.data() + m_out_read, take);
                m_out_read += take;
                filled += take;
                continue;
            }
            // Refill the decode buffer.
            if (m_in.pos == m_in.size) {
                size_t got = std::fread(m_in_buf.data(), 1, m_in_buf.size(), m_file);
                if (got == 0) {
                    if (std::ferror(m_file)) throw malformed_("read error");
                    return filled;  // compressed stream exhausted
                }
                m_compressed_read += got;
                m_in = {m_in_buf.data(), got, 0};
            }
            ZSTD_outBuffer zout{m_out_buf.data(), m_out_buf.size(), 0};
            size_t rc = ZSTD_decompressStream(m_dctx, &zout, &m_in);
            if (ZSTD_isError(rc)) {
                throw malformed_(std::string("zstd: ") + ZSTD_getErrorName(rc) +
                                 " (archives need zstd >= 1.4; this reader accepts the "
                                 "--long=31 window)");
            }
            m_out_filled = zout.pos;
            m_out_read = 0;
        }
        return filled;
    }

    void read_exact_(void* dst, size_t n, char const* what) {
        if (read_stream_(dst, n) != n) throw malformed_(std::string("truncated ") + what);
    }

    // Member data + padding to the next 512-byte boundary.
    void read_member_data_(uint64_t size, std::vector<char>& data) {
        if (size > (uint64_t)SIZE_MAX) throw malformed_("member too large");
        data.resize(size);
        if (size) read_exact_(data.data(), size, "member data");
        size_t pad = (TAR_BLOCK - (size % TAR_BLOCK)) % TAR_BLOCK;
        if (pad) {
            char skip[TAR_BLOCK];
            read_exact_(skip, pad, "member padding");
        }
    }

    static bool is_zero_block_(unsigned char const* b) {
        for (size_t i = 0; i != TAR_BLOCK; ++i) {
            if (b[i] != 0) return false;
        }
        return true;
    }

    // Tar numeric field: octal ASCII, or base-256 when the first byte has the
    // high bit set (large sizes).
    uint64_t parse_size_(unsigned char const* field, size_t len) const {
        if (field[0] & 0x80) {
            uint64_t v = field[0] & 0x7f;
            for (size_t i = 1; i != len; ++i) v = (v << 8) | field[i];
            return v;
        }
        uint64_t v = 0;
        size_t i = 0;
        while (i < len and (field[i] == ' ' or field[i] == '\0')) ++i;
        for (; i < len and field[i] >= '0' and field[i] <= '7'; ++i) {
            v = (v << 3) | (uint64_t)(field[i] - '0');
        }
        return v;
    }

    static std::string header_name_(unsigned char const* hdr) {
        auto field_str = [](unsigned char const* f, size_t len) {
            size_t n = 0;
            while (n < len and f[n] != '\0') ++n;
            return std::string((char const*)f, n);
        };
        std::string name = field_str(hdr, 100);
        // ustar prefix field (POSIX): prepended with '/' when present.
        if (std::memcmp(hdr + 257, "ustar", 5) == 0) {
            std::string prefix = field_str(hdr + 345, 155);
            if (!prefix.empty()) name = prefix + "/" + name;
        }
        return name;
    }

    // Pax records: "<len> <key>=<value>\n", len = whole record in bytes.
    void parse_pax_(uint64_t size, std::string& pax_path, uint64_t& pax_size,
                    bool& pax_has_size) {
        std::vector<char> buf;
        read_member_data_(size, buf);
        size_t pos = 0;
        while (pos < buf.size()) {
            size_t sp = pos;
            while (sp < buf.size() and buf[sp] != ' ') ++sp;
            if (sp == buf.size()) break;
            uint64_t rec_len = 0;
            for (size_t i = pos; i != sp; ++i) {
                if (buf[i] < '0' or buf[i] > '9') throw malformed_("bad pax record length");
                rec_len = rec_len * 10 + (uint64_t)(buf[i] - '0');
            }
            if (rec_len < (sp - pos) + 2 or pos + rec_len > buf.size()) {
                throw malformed_("bad pax record");
            }
            // record body: "<key>=<value>" followed by '\n' at pos+rec_len-1
            size_t body = sp + 1;
            size_t end = pos + rec_len - 1;  // points at '\n'
            size_t eq = body;
            while (eq < end and buf[eq] != '=') ++eq;
            if (eq < end) {
                std::string key(buf.data() + body, eq - body);
                std::string value(buf.data() + eq + 1, end - (eq + 1));
                if (key == "path") {
                    pax_path = value;
                } else if (key == "size") {
                    pax_size = std::strtoull(value.c_str(), nullptr, 10);
                    pax_has_size = true;
                }
            }
            pos += rec_len;
        }
    }

    std::string m_path;
    std::FILE* m_file = nullptr;
    ZSTD_DCtx* m_dctx = nullptr;
    std::vector<char> m_in_buf;
    std::vector<char> m_out_buf;
    ZSTD_inBuffer m_in{nullptr, 0, 0};
    size_t m_out_filled = 0;  // valid bytes in m_out_buf
    size_t m_out_read = 0;    // consumed bytes in m_out_buf
    uint64_t m_compressed_read = 0;
    uint64_t m_compressed_total = 0;
};

// Decode just the archive's first member, which the format requires to be
// MANIFEST.txt: the genome basenames in canonical order (line i = color i).
// Cheap -- only the first few compressed KiB are touched. Throws if the
// archive does not follow the format.
inline std::vector<std::string> read_archive_manifest(std::string const& archive_path) {
    tar_zst_reader reader(archive_path);
    std::string name;
    std::vector<char> data;
    if (!reader.next_member(name, data)) {
        throw std::runtime_error("archive is empty: " + archive_path);
    }
    if (name != "MANIFEST.txt") {
        throw std::runtime_error(
            "first archive member is '" + name +
            "', expected MANIFEST.txt: the archive must follow the pangenome collection "
            "format (tar of plain FASTAs with MANIFEST.txt first, zstd --long compressed; "
            "see fulgor's scripts/zenodo-benchmark/make_pangenome_tar.py)");
    }
    std::vector<std::string> names;
    size_t pos = 0;
    while (pos < data.size()) {
        size_t nl = pos;
        while (nl < data.size() and data[nl] != '\n') ++nl;
        size_t end = nl;
        if (end > pos and data[end - 1] == '\r') --end;
        if (end > pos) names.emplace_back(data.data() + pos, end - pos);
        pos = nl + 1;
    }
    if (names.empty()) {
        throw std::runtime_error("MANIFEST.txt is empty in archive: " + archive_path);
    }
    return names;
}

}  // namespace cdbg

#endif  // CDBG_WITH_ZSTD
