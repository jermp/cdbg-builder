#pragma once

// LZ-replay emission log. See the design rationale in bucket_ingester.hpp's
// archive section; the short version:
//
// A zstd match proves that a region of the decompressed tar stream is
// byte-identical to an earlier region. Super-k-mer BOUNDARIES are local
// decisions (two adjacent junction windows, ~k+1 bases), so inside a match
// (away from its edges) the super-k-mer decomposition repeats exactly. The
// ingest therefore LOGS, for every emitted super-k-mer, where it started in
// the raw stream and what it was (length, bucket, flags); a later match
// replays the logged records of its interior with the new color, and only
// the match edges are scanned.
//
// Coordinates are RAW DECOMPRESSED TAR STREAM offsets (bytes, including
// newlines and tar headers): that is the space zstd matches live in, and
// byte equality there carries line structure and record structure with it.
//
// Everything is copied VERBATIM on replay -- boundary positions, bucket ids,
// ownership bits, run-terminus flags -- because every window deciding them
// lies inside the match. Concretely: a cut between consecutive supers at
// boundary k-mer X exists iff jmin(X) != jmin(X+1) (jmin(j) = canonical
// minimizer of the (k-1)-mer at base j), and ownership of X is left-super iff
// jmin(X) < jmin(X+1); both junction windows span bases [X, X+k-1] -- the
// boundary k-mer itself, i.e. the first k bases of the replayed super. So a
// replayed entry whose bases are byte-identical to its source carries
// provably identical splice decisions, and the scanned gap next to it is
// handed the complementary ownership bit (exactly-one invariant). The edge
// flags are protected by per-entry guards (anchor maps to an exact base,
// extent inside the trimmed match window, chain continuity, BEGIN/END only
// at true run edges); any violation stops the group and the region is
// scanned normally.
//
// Threading: each worker builds the blob of the member it is processing
// (single-threaded append, naturally anchor-sorted) and publishes it to the
// registry when the member completes. Lookups take shared_ptr copies under a
// mutex, so retention can drop old blobs while a reader still holds one.

#include <algorithm>
#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

namespace cdbg {

namespace replay {

// One logged super-k-mer. 24 bytes; ~1 entry per 7 bases of sequence.
struct entry {
    uint64_t anchor;    // raw stream offset of the super-k-mer's FIRST base
    uint64_t key_off;   // offset of its packed dedup key in the blob's key pool
    uint32_t bucket;    // bucket id (verbatim on replay)
    uint16_t base_len;  // bases spanned (longer supers are simply not logged)
    uint8_t flags;      // SK_FLAG_* (verbatim on replay; see header comment)
};
static_assert(sizeof(entry) == 24, "entry packs to 24 bytes");

// Byte length of the packed dedup key ([varint base_len][2-bit packed bases],
// exactly as per_thread_bucket_buffers::append builds it) for a logged
// base_len (<= 65535, so the varint is at most 3 bytes).
inline uint32_t packed_key_len(uint32_t base_len) {
    return (base_len < 0x80 ? 1u : base_len < 0x4000 ? 2u : 3u) + (base_len + 3) / 4;
}

// The emission log of one archive member, anchor-sorted by construction.
// `keys` holds each entry's packed dedup key at entry.key_off: replay copies
// those bytes instead of re-packing the bases, which is the expensive part
// of emitting a super-k-mer (the minimizer scan being the other; replay
// skips both).
struct member_blob {
    uint64_t raw_begin = 0;  // member payload's raw stream range
    uint64_t raw_end = 0;
    std::vector<entry> entries;
    std::vector<uint8_t> keys;  // concatenated packed keys, in entry order

    // RAM this log holds (capacity, not size: what the allocator really keeps).
    uint64_t bytes() const {
        return entries.capacity() * sizeof(entry) + keys.capacity();
    }

    // First index with anchor >= pos.
    size_t lower_bound(uint64_t pos) const {
        return (size_t)(std::lower_bound(entries.begin(), entries.end(), pos,
                                         [](entry const& e, uint64_t p) { return e.anchor < p; }) -
                        entries.begin());
    }
};

// Published blobs, keyed by raw range; lookup by any raw position. Retention
// is a DIRECT BYTE CAP on the held logs (entries + key pools): when a publish
// pushes the total over the cap, the blobs that are oldest in the raw stream
// are dropped until it fits -- i.e. the cap buys as much lookback as it can
// afford, and a match whose source fell behind it simply falls back to
// scanning. The log density is ~5 B per raw byte of sequence (~1 super per
// ~6.6 raw bytes: 24 B of entry + ~10 B of packed key), so e.g. a 4 GiB cap
// gives ~0.8 GiB of raw-stream lookback. (zstd --long=31 can reference 2 GiB
// back; covering ALL of it would need ~10 GiB of logs.)
struct log_registry {
    explicit log_registry(uint64_t max_bytes) : m_cap(max_bytes) {}

    void publish(std::shared_ptr<member_blob> blob, uint64_t /*head_raw_pos*/) {
        std::lock_guard<std::mutex> lk(m_mu);
        m_bytes += blob->bytes();
        // Insert sorted by raw_begin (members complete out of order).
        auto it = std::lower_bound(m_blobs.begin(), m_blobs.end(), blob->raw_begin,
                                   [](std::shared_ptr<member_blob> const& b, uint64_t p) {
                                       return b->raw_begin < p;
                                   });
        m_blobs.insert(it, std::move(blob));
        size_t drop = 0;
        while (drop < m_blobs.size() - 1 and m_bytes > m_cap) {
            m_bytes -= m_blobs[drop]->bytes();
            ++drop;
        }
        if (drop) m_blobs.erase(m_blobs.begin(), m_blobs.begin() + drop);
    }

    uint64_t held_bytes() const {
        std::lock_guard<std::mutex> lk(m_mu);
        return m_bytes;
    }

    // The blob whose payload range contains `pos`, or nullptr (member still
    // in flight, dropped by retention, or pos lands between members).
    std::shared_ptr<member_blob> lookup(uint64_t pos) const {
        std::lock_guard<std::mutex> lk(m_mu);
        auto it = std::upper_bound(
            m_blobs.begin(), m_blobs.end(), pos,
            [](uint64_t p, std::shared_ptr<member_blob> const& b) { return p < b->raw_begin; });
        if (it == m_blobs.begin()) return nullptr;
        --it;
        if (pos >= (*it)->raw_end) return nullptr;
        return *it;
    }

private:
    mutable std::mutex m_mu;
    std::vector<std::shared_ptr<member_blob>> m_blobs;  // sorted by raw_begin
    uint64_t m_cap;
    uint64_t m_bytes = 0;  // sum of held blobs' bytes()
};

// Replay instrumentation (printed in the bucket-write summary).
struct counters {
    uint64_t segments = 0;          // match segments attached to members
    uint64_t segments_no_blob = 0;  // source not in the registry (in flight / evicted)
    uint64_t groups_replayed = 0;   // spliced entry groups
    uint64_t entries_rejected = 0;  // entries skipped by a consistency guard
    uint64_t entries_replayed = 0;  // super-k-mers emitted without scanning
    uint64_t kmers_replayed = 0;    // k-mers covered by replayed supers
    uint64_t kmers_scanned = 0;     // k-mers covered by minimizer scanning

    void add(counters const& o) {
        segments += o.segments;
        segments_no_blob += o.segments_no_blob;
        groups_replayed += o.groups_replayed;
        entries_rejected += o.entries_rejected;
        entries_replayed += o.entries_replayed;
        kmers_replayed += o.kmers_replayed;
        kmers_scanned += o.kmers_scanned;
    }
};

}  // namespace replay

}  // namespace cdbg
