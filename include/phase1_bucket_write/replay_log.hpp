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

// One logged super-k-mer: 19 bytes (packed), ~1 per 6.6 raw bytes of stream,
// i.e. ~2.9 B of log per raw byte -- the FULL 2 GiB zstd --long=31 reference
// window fits in under 6 GiB of log (the default cap). key_hash is the
// wyhash of the super's dedup key, recorded so a replayed occurrence can be
// emitted as a DITTO -- colors-plus-reference, no packing/hashing/base reads
// (see per_thread_bucket_buffers::append_ditto). It propagates verbatim
// through replay chains: identical bases means identical key means identical
// hash, and the chain's root was a real scan that wrote the full record to
// the same (verbatim-copied) bucket, so every ditto resolves there.
// (History: 24-byte entries + a packed-key pool cost ~5 B/raw -- a 4 GiB cap
// bought only 0.8 GiB of lookback, 32% replay on SE-50K; 12-byte entries
// fixed the lookback but replay still re-packed/re-hashed/re-deduped every
// super, which is most of the cost scanning pays -- 656 s vs the 633 s
// scan baseline. Dittos are the colored analogue of GGCAT3's lz-copyback
// skip, which is only legal uncolored.) Anchors are member-RELATIVE; a
// member >= 4 GiB stops logging there, breaking replay chains, never
// correctness.
#pragma pack(push, 1)
struct entry {
    uint64_t key_hash;    // wyhash of [varint len][packed bases] (ditto reference)
    uint32_t anchor_rel;  // super's first base, as an offset into the member payload
    uint32_t bucket;      // bucket id (verbatim on replay)
    uint16_t base_len;    // bases spanned (longer supers are simply not logged)
    uint8_t flags;        // SK_FLAG_* (verbatim on replay; see header comment)
};
#pragma pack(pop)
static_assert(sizeof(entry) == 19, "entry packs to 19 bytes");

// The emission log of one archive member, anchor-sorted by construction.
struct member_blob {
    uint64_t raw_begin = 0;  // member payload's raw stream range
    uint64_t raw_end = 0;
    std::vector<entry> entries;

    // Absolute raw-stream anchor of a logged super-k-mer.
    uint64_t anchor(entry const& e) const { return raw_begin + e.anchor_rel; }

    // RAM this log holds (capacity, not size: what the allocator really keeps).
    uint64_t bytes() const { return entries.capacity() * sizeof(entry); }

    // First index with absolute anchor >= pos.
    size_t lower_bound(uint64_t pos) const {
        if (pos <= raw_begin) return 0;
        uint64_t const rel = pos - raw_begin;
        if (rel > UINT32_MAX) return entries.size();
        return (size_t)(std::lower_bound(entries.begin(), entries.end(), (uint32_t)rel,
                                         [](entry const& e, uint32_t p) {
                                             return e.anchor_rel < p;
                                         }) -
                        entries.begin());
    }
};

// Published blobs, keyed by raw range; lookup by any raw position. Retention
// is a DIRECT BYTE CAP on the held logs: when a publish pushes the total over
// the cap, the blobs that are oldest in the raw stream are dropped until it
// fits -- i.e. the cap buys as much lookback as it can afford, and a match
// whose source fell behind it simply falls back to scanning. At ~2.9 B of
// log per raw byte, the default 6 GiB cap covers the full 2 GiB that zstd
// --long=31 can reference (~5.8 GiB of log), so with the default cap nothing
// is ever evicted that a match could still point at.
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
