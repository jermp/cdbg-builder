#pragma once

// Minimizer-based bucketing ingest. Each input file is one color.
//
// For every ACGT-only run in every sequence, we slide a window of (k-m+1)
// m-mers and find the canonical-ntHash minimum. Whenever the window's minimum
// changes, the current super-k-mer ends and a new one begins. Each super-k-mer
// is appended to the bucket file selected by `(min_hash >> 1) % B`,
// matching GGCAT's bucket-id derivation in cn_nthash.rs.
//
// The output is a directory of B bucket files, each holding a stream of
// super-k-mer records (see super_kmer.hpp). Thread safety: each ingest worker
// holds a private per_thread_bucket_buffers; concurrency on the shared bucket
// files is one mutex per bucket.

#include <atomic>
#include <cassert>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <iostream>
#include <mutex>
#include <thread>
#include <unordered_map>
#include <vector>

#include "phase1_bucket_write/archive_reader.hpp"
#include "phase1_bucket_write/bucket_io.hpp"
#include "kmer.hpp"
#include "phase1_bucket_write/minimizer.hpp"
#include "phase1_bucket_write/seq_reader.hpp"
#include "phase1_bucket_write/super_kmer.hpp"

namespace cdbg {

namespace detail {

// Emit super-k-mers for a SUB-RANGE of an ACGT-only run: the k-mers
// [lo_kmer, hi_kmer] of a run of length L (2-bit bases). This is the core
// behind emit_super_kmers (full run: lo=0, hi=L-k, all four edge flags true)
// and the splice primitive of the LZ-replay ingest: when a long zstd match
// proves a region repeats an earlier one, the repeated interior's emissions
// are copied from the emission log, and only the match EDGES are scanned --
// with this function, cut at a super-k-mer boundary known from the log.
//
// A cut point is a boundary k-mer B shared by two consecutive super-k-mers
// (the left one ends at B, the right one starts at B). At a cut the four
// edge parameters carry what the scan cannot see across the cut, copied from
// the log of the earlier occurrence (the minimizer windows deciding them lie
// inside the match, so they are identical):
//   left_is_acgt_begin  -- first emitted super gets SK_FLAG_IS_ACGT_BEGIN
//                          (true only when lo_kmer is the true run begin)
//   left_owns_first     -- does the first super OWN its first k-mer
//                          (at a left cut: the source super's OWNS_FIRST)
//   right_is_acgt_end   -- last emitted super gets SK_FLAG_IS_ACGT_END; also
//                          enables the suffix-junction check of the last
//                          k-mer (a true run end can still split there)
//   right_owns_last     -- does the last super OWN its last k-mer
//                          (at a right cut: the source super's OWNS_LAST)
template <typename Sink>
inline void emit_super_kmers_range(uint8_t const* bases, uint32_t L, uint32_t k, uint32_t m,
                                   uint32_t color, uint32_t num_buckets, Sink& sink,
                                   uint32_t lo_kmer, uint32_t hi_kmer, bool left_is_acgt_begin,
                                   bool left_owns_first, bool right_is_acgt_end,
                                   bool right_owns_last)  //
{
    assert(L >= k);                // caller only emits runs with run_len >= k
    const uint32_t K = L - k + 1;  // number of k-mers; (k-1)-mers indexed by 0..K
    assert(lo_kmer <= hi_kmer and hi_kmer < K);
    (void)K;
    // Work in the LOCAL frame of the range: P points at the first base of
    // k-mer lo_kmer, and k-mer/junction indices below are relative to it.
    // All minimizer windows read stay within the run: the rightmost
    // (k-1)-mer touched is KL (only at a true run end), spanning bases
    // [hi_kmer+1, hi_kmer+k-1] <= L-1.
    uint8_t const* const P = bases + lo_kmer;
    const uint32_t KL = hi_kmer - lo_kmer + 1;  // k-mers in range

    // Minimize over (k-1)-mers, NOT k-mers. A (k-1)-mer has (k-1)-m+1 = k-m m-mers, so the
    // window is W = k - m. This is what co-locates branches: every dBG edge
    // X->Y shares its junction (k-1)-mer S = suffix(X) = prefix(Y), and both
    // endpoints route to bucket(min(S)). A branch X->{Y1,Y2} shares one S, so
    // X, Y1 and Y2 all land in bucket(min(S)) -- the branch is locally visible
    // in one bucket. (k-mer minimizers, W = k-m+1, scattered the two arms into
    // different buckets so no bucket saw the branch -> strict-topology
    // internal-branch failures.) It also makes each k-mer's primary bucket
    // intrinsic: X is primary in bucket(min(prefix(X))), foreign elsewhere.
    const uint32_t W = k - m;  // window size, in m-mer indices (a (k-1)-mer)

    // Skip the bottom bit to match GGCAT's "uniqueness-flag" reservation,
    // then map the minimizer hash into [0, num_buckets) with a modulo.
    // num_buckets need not be a power of two (it's sized from the RAM model),
    // and the divide is negligible here: once per super-k-mer, dwarfed by the
    // per-base ntHash/minimizer scan.
    //
    // A multiply-shift range reduction (h * B >> 64) was tried and REVERTED:
    // it maps proportionally to the hash VALUE, so it needs h uniform over
    // [0, 2^64). But canonical_mhash = min(fwd, rc) is biased toward small
    // values (the min of two uniforms), and the >>1 caps it at 2^63 -- so the
    // reduction piled almost everything into a few low buckets (2353/11915
    // nonempty, max bucket 243 MiB), collapsing dedup. The modulo keys on the
    // LOW bits, which stay uniform even when the magnitude is skewed.
    auto bucket_of = [&](uint64_t h) -> uint32_t { return (uint32_t)((h >> 1) % num_buckets); };

    // O(1)-space sliding-window minimizer: it owns the ntHash roll and re-scans
    // on expiry (no ring buffer, no modulo). init() covers (k-1)-mer 0's window.
    windowed_min mq;
    if (!mq.init(P, m, (int32_t)W)) return;  // run is ACGT-only, shouldn't happen

    uint32_t run_a;  // first (k-1)-mer index of the running minimizer block
    bool is_first_super = true;
    bool cur_owns_first = left_owns_first;  // injected at a left cut; true at a run begin
    uint64_t cur_min;
    uint32_t jstart;
    if (left_is_acgt_begin) {
        // True run begin: junction 0 is k-mer 0's own prefix junction.
        cur_min = mq.min_hash();  // minimizer of (k-1)-mer 0 (local frame)
        run_a = 0;
        jstart = 1;
    } else {
        // LEFT CUT: local junction 0 is the boundary junction itself -- the
        // last junction of the PREVIOUS super's minimizer run (its comparison
        // against the next run was decided by the source scan and injected as
        // left_owns_first). Including it here would fake an immediate split
        // and emit a spurious one-k-mer super. Start the walk at junction 1,
        // the first junction of the first super's own run; its super spans
        // k-mers from run_a - 1 = 0, the shared boundary k-mer, as in the
        // source.
        mq.advance();
        cur_min = mq.min_hash();  // minimizer of (k-1)-mer 1 (local frame)
        run_a = 1;
        jstart = 2;
    }
    uint32_t cur_bucket = bucket_of(cur_min);

    auto emit_super = [&](uint32_t first_kmer, uint32_t last_kmer, uint32_t bucket,
                          bool is_run_begin, bool is_run_end, bool owns_first, bool owns_last) {
        uint32_t base_start = first_kmer;
        uint32_t base_len = (last_kmer - first_kmer) + k;
        uint8_t flags = 0;
        if (is_run_begin) flags |= SK_FLAG_IS_ACGT_BEGIN;
        if (is_run_end) flags |= SK_FLAG_IS_ACGT_END;
        if (owns_first) flags |= SK_FLAG_OWNS_FIRST;
        if (owns_last) flags |= SK_FLAG_OWNS_LAST;
        sink.append(bucket, flags, color, P + base_start, base_len);
    };

    // Walk the (k-1)-mers j = 1..K. A maximal run [run_a..b] of equal-minimizer
    // (k-1)-mers becomes a super-k-mer spanning k-mers [run_a-1 .. b] (clamped
    // at the read start): the k-mers whose prefix OR suffix junction is in the
    // run. Consecutive supers therefore share exactly their boundary k-mer
    // X_b (k-overlap): it is the last k-mer of one super (its prefix junction
    // P_b is in this run) and the begin-ignored first k-mer of the next (its
    // suffix junction P_{b+1} starts the next run). bucket(min P_b) != bucket(min
    // P_{b+1}) is exactly when that k-mer lands in two buckets -- the BCALM2
    // "k-mer in two buckets iff its left and right minimizers differ" rule.
    //
    // Ownership (which bucket COLORS the shared k-mer): X = A.last = B.first is
    // colored in bucket(min(mA, mB)). At the split mA = cur_min, mB = new_min:
    // the ending super A owns its last X iff mA < mB; the starting super B owns
    // its first X iff mB < mA. (mA != mB at a split, so exactly one owns it.)
    // At a true run end the suffix junction of the LAST k-mer (local
    // (k-1)-mer KL) can still split -- a trailing one-k-mer super whose
    // prefix and suffix minimizers differ. At a RIGHT CUT that junction was
    // already decided by the source scan (and injected as right_owns_last),
    // so the walk stops at KL-1.
    const uint32_t jmax = right_is_acgt_end ? KL : KL - 1;
    for (uint32_t j = jstart; j <= jmax; ++j) {
        mq.advance();  // slide to (k-1)-mer j's window (rightmost m-mer j+k-m-1)
        uint64_t new_min = mq.min_hash();  // minimizer of (k-1)-mer j
        if (new_min != cur_min) {
            uint32_t first_kmer = (run_a == 0) ? 0 : run_a - 1;
            bool owns_last = (cur_min < new_min);
            emit_super(first_kmer, j - 1, cur_bucket, is_first_super and left_is_acgt_begin,
                       /*is_run_end=*/false, cur_owns_first, owns_last);
            is_first_super = false;
            cur_owns_first = (new_min < cur_min);  // B owns its first X iff mB < mA
            cur_min = new_min;
            cur_bucket = bucket_of(new_min);
            run_a = j;
        }
    }
    uint32_t first_kmer = (run_a == 0) ? 0 : run_a - 1;
    // Final super: at a true run end its last k-mer is the ACGT-end terminus
    // (always owned); at a right cut, ownership of the boundary k-mer was
    // injected. Its first k-mer ownership was decided at the preceding split.
    emit_super(first_kmer, KL - 1, cur_bucket, is_first_super and left_is_acgt_begin,
               /*is_run_end=*/right_is_acgt_end, cur_owns_first,
               /*owns_last=*/right_owns_last);
}

// Emit super-k-mers for a whole ACGT-only run of length L (>= k).
// `bases` holds 2-bit-encoded bases. Records are appended via `sink` to the
// appropriate bucket files.
inline void emit_super_kmers(uint8_t const* bases, uint32_t L, uint32_t k, uint32_t m,
                             uint32_t color, uint32_t num_buckets,
                             per_thread_bucket_buffers& sink)  //
{
    emit_super_kmers_range(bases, L, k, m, color, num_buckets, sink, /*lo_kmer=*/0,
                           /*hi_kmer=*/L - k, /*left_is_acgt_begin=*/true,
                           /*left_owns_first=*/true, /*right_is_acgt_end=*/true,
                           /*right_owns_last=*/true);
}

inline void ingest_file_bucketed(std::string const& path, uint32_t k, uint32_t m,
                                 uint32_t num_buckets, uint32_t color,
                                 per_thread_bucket_buffers& sink) {
    auto& prof = bucket_prof();
    seq_reader r(path);
    char const* s = nullptr;
    size_t l = 0;
    std::vector<uint8_t> bases_buf;
    // Accumulate the scan/decode timer in a local and flush it to the shared
    // atomic once per file (below), instead of fetch_add-ing the contended
    // global counter once per ACGT run in the hot loop.
    uint64_t scan_ns = 0;
    for (;;) {
        auto t_read = bucket_write_prof::clock::now();
        bool ok = r.next(s, l);
        prof.ns_seq_read.fetch_add(bucket_write_prof::since(t_read), std::memory_order_relaxed);
        if (!ok) break;
        auto t_body = bucket_write_prof::clock::now();
        // One scratch buffer per sequence, grown (never per-run resized) to the
        // sequence length; runs are written into its front [0, run_len).
        if (bases_buf.size() < l) bases_buf.resize(l);
        uint8_t* buf = bases_buf.data();
        size_t pos = 0;
        while (pos < l) {
            // Single pass: scan an ACGT-only run starting at pos, decoding each
            // base to 2-bit straight into `buf` and stopping at the first
            // non-ACGT char. (Previously a scan-for-end loop and a separate
            // decode loop each called nuc_to_2bit over the run -- two passes;
            // this is one.) This scan + decode is what a SIMD FASTX parser
            // replaces; time it separately from emit_super_kmers.
            auto t_scan = bucket_write_prof::clock::now();
            size_t run_len = 0;
            while (pos < l) {
                uint8_t b = nuc_to_2bit(s[pos]);
                if (b == 0xff) break;
                buf[run_len++] = b;
                ++pos;
            }
            scan_ns += bucket_write_prof::since(t_scan);
            if (run_len >= k) {
                emit_super_kmers(buf, (uint32_t)run_len, k, m, color, num_buckets, sink);
            }
            while (pos < l and nuc_to_2bit(s[pos]) == 0xff) ++pos;
        }
        prof.ns_loop_body.fetch_add(bucket_write_prof::since(t_body), std::memory_order_relaxed);
    }
    prof.ns_scan2bit.fetch_add(scan_ns, std::memory_order_relaxed);
    prof.n_files.fetch_add(1, std::memory_order_relaxed);
}

// Ingest one genome handed over as an in-memory PLAIN FASTA buffer (an
// archive member). Mirrors ingest_file_bucketed exactly, except that the
// FASTA is parsed in place: no kseq, no per-record sequence copy. Line
// breaks inside a sequence are skipped WITHOUT breaking the ACGT run (they
// are formatting, not sequence), while any other non-ACGT byte (N, ...) and
// a record boundary end the run -- the same run decomposition kseq + the
// file path produces, so -i and -a yield identical super-k-mer streams.
inline void ingest_buffer_bucketed(char const* s, size_t l, uint32_t k, uint32_t m,
                                   uint32_t num_buckets, uint32_t color,
                                   per_thread_bucket_buffers& sink) {
    auto& prof = bucket_prof();
    auto t_body = bucket_write_prof::clock::now();
    std::vector<uint8_t> bases_buf(l);  // 2-bit scratch; runs are written at its front
    uint8_t* buf = bases_buf.data();
    uint64_t scan_ns = 0;
    size_t pos = 0;
    bool at_line_start = true;
    while (pos < l) {
        if (at_line_start and s[pos] == '>') {
            // Record header: skip the whole line (it may contain ACGT letters
            // in the description, which are not sequence).
            while (pos < l and s[pos] != '\n') ++pos;
            if (pos < l) ++pos;  // consume '\n'; still at line start
            continue;
        }
        // Scan one ACGT run, decoding to 2-bit. '\n'/'\r' are skipped without
        // ending the run unless the next line is a new record's header.
        auto t_scan = bucket_write_prof::clock::now();
        size_t run_len = 0;
        while (pos < l) {
            char const c = s[pos];
            uint8_t const b = nuc_to_2bit(c);
            if (b != 0xff) {
                buf[run_len++] = b;
                ++pos;
                at_line_start = false;
                continue;
            }
            if (c == '\n') {
                ++pos;
                at_line_start = true;
                if (pos < l and s[pos] == '>') break;  // record boundary ends the run
                continue;
            }
            if (c == '\r') {
                ++pos;
                continue;
            }
            break;  // genuine non-ACGT base (N, ...) ends the run
        }
        scan_ns += bucket_write_prof::since(t_scan);
        if (run_len >= k) {
            emit_super_kmers(buf, (uint32_t)run_len, k, m, color, num_buckets, sink);
        }
        // Skip separators (non-ACGT bases, blank lines) up to the next run or header.
        while (pos < l) {
            char const c = s[pos];
            if (at_line_start and c == '>') break;
            if (nuc_to_2bit(c) != 0xff) break;
            at_line_start = (c == '\n');
            ++pos;
        }
    }
    prof.ns_loop_body.fetch_add(bucket_write_prof::since(t_body), std::memory_order_relaxed);
    prof.ns_scan2bit.fetch_add(scan_ns, std::memory_order_relaxed);
    prof.n_files.fetch_add(1, std::memory_order_relaxed);
}

}  // namespace detail

// Parallel driver. Spawns `num_threads` workers, each pulling files from a
// shared queue. `done` (if non-null) is incremented after each file finishes.
inline void ingest_bucketed(std::vector<std::string> const& files, uint32_t k, uint32_t m,
                            uint32_t num_buckets, bucket_writer& writer, uint32_t num_threads,
                            std::atomic<uint64_t>* done = nullptr,
                            std::vector<uint64_t> const* file_sizes = nullptr,
                            std::atomic<uint64_t>* done_bytes = nullptr) {
    if (num_threads == 0) num_threads = 1;
    std::atomic<size_t> next{0};
    std::vector<std::thread> workers;
    workers.reserve(num_threads);

    // A file that cannot be ingested (missing, unreadable, truncated/corrupt
    // gzip) MUST fail the build: its genome would otherwise just be absent
    // from the graph -- every k-mer set, color set and the output metadata
    // silently wrong. (Observed: a bad 50K-file corpus "built" in 2.8 s with
    // tiny output and 50K stderr lines nobody read.) Workers log every bad
    // file and keep draining the queue (so ALL bad files get listed in one
    // run), then the driver throws.
    std::atomic<uint64_t> failed{0};
    std::mutex err_mu;
    std::string first_err;

    auto run = [&]() {
        per_thread_bucket_buffers bufs(writer);
        for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= files.size()) break;
            try {
                detail::ingest_file_bucketed(files[i], k, m, num_buckets, (uint32_t)i, bufs);
            } catch (std::exception& e) {
                std::cerr << "error ingesting " << files[i] << ": " << e.what() << '\n';
                failed.fetch_add(1, std::memory_order_relaxed);
                std::lock_guard<std::mutex> lk(err_mu);
                if (first_err.empty()) first_err = files[i] + ": " + e.what();
            }
            if (done) done->fetch_add(1, std::memory_order_relaxed);
            // Advance the byte-based progress by this file's on-disk size, so
            // the bar tracks work (bytes) rather than file count -- files vary
            // ~3x in size, so file-% badly misreports true progress.
            if (done_bytes and file_sizes and i < file_sizes->size())
                done_bytes->fetch_add((*file_sizes)[i], std::memory_order_relaxed);
        }
        bufs.flush_all();
    };

    for (uint32_t t = 0; t < num_threads; ++t) workers.emplace_back(run);
    for (auto& w : workers) w.join();

    if (failed.load() != 0) {
        throw std::runtime_error("failed to ingest " + std::to_string(failed.load()) +
                                 " input file(s); first error: " + first_err);
    }
}

#ifdef CDBG_WITH_ZSTD

// Parallel driver for pangenome archive input (-a): ONE demuxer (the calling
// thread) streams the tar.zst -- zstd decode + tar parse -- and hands whole
// plain-FASTA members to `num_threads` ingest workers through a bounded
// queue. Colors come from the manifest (member basename -> manifest index),
// NOT from completion order, so worker scheduling cannot change the output.
//
// Why one decoder is enough: zstd inflates at ~1 GB/s on one core, several
// times what the workers' scan+flush pipeline consumes; splitting the decode
// would buy nothing and a single pass keeps the --long window (2 GiB) mapped
// once. The queue is bounded in BYTES (not items) so RAM stays put when
// members vary in size; a member larger than the whole budget is still
// admitted when the queue is empty (forward progress), so the bound degrades
// gracefully rather than deadlocking on human-scale genomes.
//
// `done` counts ingested members; `done_bytes` tracks COMPRESSED bytes
// consumed, so the progress bar runs against the archive's file size.
inline void ingest_archive_bucketed(std::string const& archive_path, uint32_t k, uint32_t m,
                                    uint32_t num_buckets, bucket_writer& writer,
                                    uint32_t num_threads,
                                    std::vector<std::string> const& manifest,
                                    std::atomic<uint64_t>* done = nullptr,
                                    std::atomic<uint64_t>* done_bytes = nullptr) {
    if (num_threads == 0) num_threads = 1;

    std::unordered_map<std::string, uint32_t> color_of;
    color_of.reserve(manifest.size());
    for (uint32_t i = 0; i != (uint32_t)manifest.size(); ++i) {
        if (!color_of.emplace(manifest[i], i).second) {
            throw std::runtime_error("duplicate name in MANIFEST.txt: " + manifest[i]);
        }
    }

    struct item {
        uint32_t color;
        std::vector<char> data;
    };
    std::mutex mu;
    std::condition_variable cv_push, cv_pop;
    std::deque<item> queue;
    uint64_t queued_bytes = 0;
    bool closed = false;
    // In-flight decompressed bytes across queued members. Enough to keep all
    // workers fed between demuxer wakeups without rebuilding a whole
    // collection in RAM; counted against bucket-write's RAM share together
    // with the decoder window (see builder.hpp).
    uint64_t const queue_budget =
        std::max<uint64_t>(256ull << 20, (uint64_t)num_threads * (32ull << 20));

    std::vector<uint8_t> seen(manifest.size(), 0);

    auto worker = [&]() {
        per_thread_bucket_buffers bufs(writer);
        for (;;) {
            item it;
            {
                std::unique_lock<std::mutex> lk(mu);
                cv_pop.wait(lk, [&] { return !queue.empty() or closed; });
                if (queue.empty()) break;  // closed and drained
                it = std::move(queue.front());
                queue.pop_front();
                queued_bytes -= it.data.size();
            }
            cv_push.notify_one();
            detail::ingest_buffer_bucketed(it.data.data(), it.data.size(), k, m, num_buckets,
                                           it.color, bufs);
            if (done) done->fetch_add(1, std::memory_order_relaxed);
        }
        bufs.flush_all();
    };

    std::vector<std::thread> workers;
    workers.reserve(num_threads);
    for (uint32_t t = 0; t < num_threads; ++t) workers.emplace_back(worker);

    auto close_queue_and_join = [&]() {
        {
            std::lock_guard<std::mutex> lk(mu);
            closed = true;
        }
        cv_pop.notify_all();
        for (auto& w : workers) w.join();
    };

    auto& prof = bucket_prof();
    try {
        tar_zst_reader reader(archive_path);
        std::string name;
        std::vector<char> data;
        for (;;) {
            // Decode time lands in the seq_read profile slot: it is this
            // mode's analog of "gzip streaming + parsing" in file mode.
            auto t_read = bucket_write_prof::clock::now();
            bool ok = reader.next_member(name, data);
            prof.ns_seq_read.fetch_add(bucket_write_prof::since(t_read),
                                       std::memory_order_relaxed);
            if (done_bytes) {
                done_bytes->store(reader.compressed_consumed(), std::memory_order_relaxed);
            }
            if (!ok) break;
            // Strip any leading directories: manifest holds basenames.
            size_t slash = name.find_last_of('/');
            std::string base = (slash == std::string::npos) ? name : name.substr(slash + 1);
            if (base == "MANIFEST.txt" or base == "SHA256SUMS.txt") continue;
            auto hit = color_of.find(base);
            if (hit == color_of.end()) {
                std::cerr << "warning: archive member '" << name
                          << "' is not in MANIFEST.txt; skipped\n";
                continue;
            }
            if (seen[hit->second]) {
                throw std::runtime_error("archive member '" + base +
                                         "' appears more than once");
            }
            seen[hit->second] = 1;
            {
                std::unique_lock<std::mutex> lk(mu);
                cv_push.wait(lk, [&] {
                    return queue.empty() or queued_bytes + data.size() <= queue_budget;
                });
                queued_bytes += data.size();
                queue.push_back(item{hit->second, std::move(data)});
            }
            cv_pop.notify_one();
            data = {};
        }
    } catch (...) {
        close_queue_and_join();
        throw;
    }
    close_queue_and_join();

    uint64_t missing = 0;
    for (size_t i = 0; i != manifest.size(); ++i) {
        if (!seen[i]) {
            if (missing < 5) {
                std::cerr << "error: genome '" << manifest[i]
                          << "' is in MANIFEST.txt but missing from the archive\n";
            }
            ++missing;
        }
    }
    if (missing) {
        throw std::runtime_error(std::to_string(missing) +
                                 " manifest genome(s) missing from the archive");
    }
}

#endif  // CDBG_WITH_ZSTD

}  // namespace cdbg
