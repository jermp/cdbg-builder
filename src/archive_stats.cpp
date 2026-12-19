// cdbg-archive-stats: measure how much of a pangenome tar.zst's decompressed
// stream is covered by LZ matches, as seen by the zstd decoder itself.
//
// Rationale: a zstd sequence "copy matchLength bytes from offset back" proves
// those bytes are identical to an earlier region of the stream. Any k-mer
// fully inside a match therefore repeats an earlier k-mer, and (except for a
// bounded neighborhood at the match edges) the super-k-mer decomposition of
// the interior repeats too. The fraction of bytes covered by LONG matches is
// the ceiling on how much minimizer-scan / dedup work an LZ-replay ingest
// could skip. This tool prints that ceiling, before we build the replay.
//
// Usage: cdbg-archive-stats <archive.tar.zst>

#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "../external/zstd-dec/zstd.h"
#include "../external/zstd-dec/zstd_seq_hook.h"

namespace {

struct stats {
    uint64_t pos = 0;       // decompressed-stream position (sequence accounting)
    uint64_t true_out = 0;  // block-accurate output total (on_blk)
    uint64_t num_seqs = 0;
    uint64_t lit_bytes = 0;
    uint64_t match_bytes = 0;
    uint64_t max_match = 0;
    // Current merged RUN of matches: zstd caps a single sequence's match
    // length (~128 KiB), so one long genome-scale repeat arrives as a chain
    // of consecutive sequences with zero literals and the same offset --
    // byte-contiguous in both target and source. Thresholding on merged runs
    // (not raw sequences) measures the true contiguity a replay can exploit.
    uint64_t run_len = 0;
    uint64_t run_off = 0;
    uint64_t num_runs = 0;
    uint64_t max_run = 0;
    // Coverage by minimum match length (powers of 4 from 64B to 1MB).
    static constexpr uint64_t LEN_T[8] = {64,     256,     1024,    4096,
                                          16384,  65536,   262144,  1048576};
    uint64_t by_len[8] = {0};
    // For matches >= 4 KiB: bytes by source distance (how far back the copy
    // reaches). Determines how much history a replay log must retain.
    static constexpr uint64_t OFF_T[6] = {16ull << 20,  64ull << 20,  256ull << 20,
                                          512ull << 20, 1024ull << 20, 2048ull << 20};
    uint64_t by_off[7] = {0};  // last bin: beyond 2 GiB (cannot happen with windowLog<=31)
};
constexpr uint64_t stats::LEN_T[8];
constexpr uint64_t stats::OFF_T[6];

void close_run(stats* s) {
    if (s->run_len == 0) return;
    ++s->num_runs;
    if (s->run_len > s->max_run) s->max_run = s->run_len;
    for (int i = 0; i < 8; ++i)
        if (s->run_len >= stats::LEN_T[i]) s->by_len[i] += s->run_len;
    if (s->run_len >= 4096) {
        int b = 0;
        while (b < 6 and s->run_off > stats::OFF_T[b]) ++b;
        s->by_off[b] += s->run_len;
    }
    s->run_len = 0;
}

void on_seq(void* ctx, size_t lit, size_t match, size_t off) {
    auto* s = static_cast<stats*>(ctx);
    if (lit != 0) close_run(s);  // literals break target contiguity
    s->pos += lit;
    s->lit_bytes += lit;
    if (match == 0) return;  // last-literals pseudo-sequence
    ++s->num_seqs;
    s->match_bytes += match;
    if (match > s->max_match) s->max_match = match;
    // Same offset and no intervening literals: the copy continues
    // byte-contiguously from the same source region -- one logical repeat.
    if (s->run_len != 0 and (uint64_t)off == s->run_off) {
        s->run_len += match;
    } else {
        close_run(s);
        s->run_len = match;
        s->run_off = off;
    }
    s->pos += match;
}

// Block hook: realign to the block-accurate output position. Sequences alone
// undercount (last-literals of each block, raw/RLE blocks); the skipped bytes
// are literals, so they also break run contiguity.
void on_blk(void* ctx, size_t decoded) {
    auto* s = static_cast<stats*>(ctx);
    s->true_out += decoded;
    if (s->pos != s->true_out) {
        s->lit_bytes += s->true_out - s->pos;
        close_run(s);
        s->pos = s->true_out;
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s <archive.tar.zst>\n", argv[0]);
        return 2;
    }
    std::FILE* f = std::fopen(argv[1], "rb");
    if (!f) {
        std::perror(argv[1]);
        return 1;
    }

    stats s;
    g_zstd_seq_hook = &on_seq;
    g_zstd_blk_hook = &on_blk;
    g_zstd_seq_hook_ctx = &s;

    ZSTD_DCtx* dctx = ZSTD_createDCtx();
    ZSTD_DCtx_setParameter(dctx, ZSTD_d_windowLogMax, 31);
    std::vector<char> inb(ZSTD_DStreamInSize());
    std::vector<char> outb(ZSTD_DStreamOutSize());
    uint64_t in_total = 0, out_total = 0;

    for (;;) {
        size_t const n = std::fread(inb.data(), 1, inb.size(), f);
        if (n == 0) break;
        in_total += n;
        ZSTD_inBuffer in{inb.data(), n, 0};
        while (in.pos < in.size) {
            ZSTD_outBuffer out{outb.data(), outb.size(), 0};
            size_t const r = ZSTD_decompressStream(dctx, &out, &in);
            if (ZSTD_isError(r)) {
                std::fprintf(stderr, "zstd: %s\n", ZSTD_getErrorName(r));
                return 1;
            }
            out_total += out.pos;
        }
    }
    std::fclose(f);
    ZSTD_freeDCtx(dctx);
    close_run(&s);  // flush the trailing run

    auto gib = [](uint64_t b) { return (double)b / (1ull << 30); };
    auto pct = [&](uint64_t b) { return out_total ? 100.0 * (double)b / (double)out_total : 0.0; };

    std::printf("compressed:    %12" PRIu64 " bytes (%.2f GiB)\n", in_total, gib(in_total));
    std::printf("decompressed:  %12" PRIu64 " bytes (%.2f GiB), ratio %.1fx\n", out_total,
                gib(out_total), in_total ? (double)out_total / (double)in_total : 0.0);
    std::printf("sequences:     %12" PRIu64 "  (mean match %.0f B, max match %" PRIu64 " B)\n",
                s.num_seqs, s.num_seqs ? (double)s.match_bytes / (double)s.num_seqs : 0.0,
                s.max_match);
    std::printf("merged runs:   %12" PRIu64 "  (mean run %.0f B, max run %" PRIu64 " B)\n",
                s.num_runs, s.num_runs ? (double)s.match_bytes / (double)s.num_runs : 0.0,
                s.max_run);
    std::printf("literal bytes: %12" PRIu64 "  (%.2f%%)\n", s.lit_bytes, pct(s.lit_bytes));
    std::printf("match bytes:   %12" PRIu64 "  (%.2f%%)\n\n", s.match_bytes, pct(s.match_bytes));

    std::printf("coverage by MINIMUM length of merged match runs (share of decompressed\n");
    std::printf("bytes inside runs at least this long -- the replayable ceiling):\n");
    char const* len_name[8] = {"64 B", "256 B", "1 KiB", "4 KiB",
                               "16 KiB", "64 KiB", "256 KiB", "1 MiB"};
    for (int i = 0; i < 8; ++i)
        std::printf("  >= %-8s %12" PRIu64 "  (%6.2f%%)\n", len_name[i], s.by_len[i],
                    pct(s.by_len[i]));

    std::printf("\nmatch bytes (runs >= 4 KiB) by source distance (how far back the\n");
    std::printf("copy reaches -- how much history a replay log must keep):\n");
    char const* off_name[7] = {"<= 16 MiB",  "<= 64 MiB", "<= 256 MiB", "<= 512 MiB",
                               "<= 1 GiB",   "<= 2 GiB",  "> 2 GiB"};
    for (int i = 0; i < 7; ++i)
        std::printf("  %-11s %12" PRIu64 "  (%6.2f%%)\n", off_name[i], s.by_off[i],
                    pct(s.by_off[i]));
    return 0;
}
