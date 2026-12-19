// Differential test for emit_super_kmers_range: the splice primitive of the
// LZ-replay ingest. Property under test:
//
//   full-scan(run) == left-scan(0 .. cut1) ++ copied-records(cut1 .. cut2)
//                     ++ right-scan(cut2 .. end)
//
// for EVERY pair of super-k-mer boundaries (cut1 <= cut2) of the full scan,
// where the copied middle and the injected edge flags come from the full
// scan's record stream (standing in for the emission log of an earlier,
// byte-identical occurrence). Equality is exact: same records, same order,
// same buckets, same flags, same bases.
//
// This is the correctness core of LZ replay: if splicing reproduces the full
// scan on every cut of every random run, replaying a match interior from the
// log and scanning only the match edges cannot change the build's output.

#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "phase1_bucket_write/minimizer.hpp"
#include "phase1_bucket_write/super_kmer.hpp"
#include "kmer.hpp"

// A stand-in sink: emit_super_kmers_range is templated on the sink type, so
// the test needs none of the bucket-file machinery.
struct recording_sink {
    struct rec {
        uint32_t bucket;
        uint8_t flags;
        uint32_t color;
        uint32_t base_start;  // offset into the run (recovered from pointer)
        uint32_t base_len;
        bool operator==(rec const& o) const {
            return bucket == o.bucket and flags == o.flags and color == o.color and
                   base_start == o.base_start and base_len == o.base_len;
        }
    };
    uint8_t const* run_base = nullptr;  // set before scanning
    std::vector<rec> recs;
    void append(uint32_t bucket, uint8_t flags, uint32_t color, uint8_t const* bases,
                uint32_t base_len) {
        recs.push_back(rec{bucket, flags, color, (uint32_t)(bases - run_base), base_len});
    }
};

// Pull in only what we need from the ingest header: emit_super_kmers_range.
// (bucket_ingester.hpp drags in the bucket-file/zstd machinery; the splice
// core lives there, so include it via the real header to test the real code.)
#include "phase1_bucket_write/bucket_io.hpp"
#include "phase1_bucket_write/bucket_ingester.hpp"

using cdbg::detail::emit_super_kmers_range;

int main() {
    std::mt19937_64 rng(0xC0FFEE);
    uint64_t trials = 0, cuts_tested = 0;

    struct km {
        uint32_t k, m;
    };
    km const combos[] = {{31, 19}, {31, 25}, {21, 11}, {15, 7}};

    for (int t = 0; t < 400; ++t) {
        km const c = combos[t % 4];
        uint32_t const k = c.k, m = c.m;
        // Random run length; mix fresh-random runs with self-repetitive ones
        // (a repeated chunk stresses equal-minimizer stretches and boundary
        // ownership ties the way real pangenome data does).
        uint32_t const L = k + (uint32_t)(rng() % 3000);
        std::vector<uint8_t> bases(L);
        if (t % 3 == 0) {
            uint32_t const chunk = 20 + (uint32_t)(rng() % 200);
            for (uint32_t i = 0; i < L; ++i)
                bases[i] = (i < chunk) ? (uint8_t)(rng() & 3) : bases[i % chunk];
        } else {
            for (auto& b : bases) b = (uint8_t)(rng() & 3);
        }
        uint32_t const num_buckets = 1 + (uint32_t)(rng() % 4096);
        uint32_t const color_full = 7;

        // Reference: full scan.
        recording_sink full;
        full.run_base = bases.data();
        emit_super_kmers_range(bases.data(), L, k, m, color_full, num_buckets, full, 0, L - k,
                               true, true, true, true);
        ++trials;
        auto const& F = full.recs;
        if (F.empty()) {
            std::fprintf(stderr, "FAIL: full scan emitted nothing (L=%u k=%u)\n", L, k);
            return 1;
        }
        // Structural sanity of the reference stream: consecutive records
        // overlap by exactly k bases (the shared boundary k-mer), exactly one
        // side owns it, first/last records carry the run-terminus flags.
        for (size_t i = 0; i + 1 < F.size(); ++i) {
            uint32_t const left_last = F[i].base_start + F[i].base_len - k;   // boundary k-mer
            if (left_last != F[i + 1].base_start) {
                std::fprintf(stderr, "FAIL: records %zu/%zu not k-overlapping\n", i, i + 1);
                return 1;
            }
            bool const lo = F[i].flags & cdbg::SK_FLAG_OWNS_LAST;
            bool const ro = F[i + 1].flags & cdbg::SK_FLAG_OWNS_FIRST;
            if (lo == ro) {
                std::fprintf(stderr, "FAIL: boundary %zu owned by %s sides\n", i,
                             lo ? "both" : "neither");
                return 1;
            }
        }
        if (!(F.front().flags & cdbg::SK_FLAG_IS_ACGT_BEGIN) or
            !(F.back().flags & cdbg::SK_FLAG_IS_ACGT_END)) {
            std::fprintf(stderr, "FAIL: run-terminus flags missing\n");
            return 1;
        }

        // Splice at every boundary pair (cap the quadratic for long streams).
        size_t const nb = F.size() - 1;  // boundaries between consecutive records
        size_t step = nb > 40 ? nb / 40 + 1 : 1;
        for (size_t b1 = 0; b1 < nb; b1 += step) {
            for (size_t b2 = b1; b2 < nb; b2 += step) {
                // Left scan covers records [0, b1]; its last record ends at
                // the boundary k-mer of (b1, b1+1). Copied middle: records
                // [b1+1, b2]. Right scan: records [b2+1, ...].
                uint32_t const cut1 = F[b1 + 1].base_start;         // boundary k-mer index
                uint32_t const cut2 = F[b2 + 1].base_start;         // boundary k-mer index
                recording_sink out;
                out.run_base = bases.data();
                uint32_t const color_new = 42;  // replay carries a NEW color
                emit_super_kmers_range(bases.data(), L, k, m, color_new, num_buckets, out, 0,
                                       cut1, /*left begin*/ true, true, /*right end*/ false,
                                       F[b1].flags & cdbg::SK_FLAG_OWNS_LAST);
                for (size_t i = b1 + 1; i <= b2; ++i) {  // replay from the "log"
                    out.recs.push_back({F[i].bucket, F[i].flags, color_new, F[i].base_start,
                                        F[i].base_len});
                }
                emit_super_kmers_range(bases.data(), L, k, m, color_new, num_buckets, out, cut2,
                                       L - k, /*left begin*/ false,
                                       F[b2 + 1].flags & cdbg::SK_FLAG_OWNS_FIRST,
                                       /*right end*/ true, true);
                ++cuts_tested;

                if (out.recs.size() != F.size()) {
                    std::fprintf(stderr,
                                 "FAIL: splice (b1=%zu b2=%zu L=%u k=%u m=%u B=%u) emitted %zu "
                                 "records, full scan %zu\n",
                                 b1, b2, L, k, m, num_buckets, out.recs.size(), F.size());
                    return 1;
                }
                for (size_t i = 0; i < F.size(); ++i) {
                    recording_sink::rec want = F[i];
                    want.color = color_new;
                    if (!(out.recs[i] == want)) {
                        std::fprintf(stderr,
                                     "FAIL: splice (b1=%zu b2=%zu L=%u k=%u m=%u B=%u) record "
                                     "%zu differs: got (bkt=%u fl=%x st=%u len=%u) want (bkt=%u "
                                     "fl=%x st=%u len=%u)\n",
                                     b1, b2, L, k, m, num_buckets, i, out.recs[i].bucket,
                                     out.recs[i].flags, out.recs[i].base_start,
                                     out.recs[i].base_len, want.bucket, want.flags,
                                     want.base_start, want.base_len);
                        return 1;
                    }
                }
            }
        }
    }
    std::printf("[test_replay_splice] ALL PASS (%" PRIu64 " runs, %" PRIu64 " splices)\n",
                (uint64_t)trials, (uint64_t)cuts_tested);
    return 0;
}
