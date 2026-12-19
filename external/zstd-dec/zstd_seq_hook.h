#ifndef ZSTD_SEQ_HOOK_H
#define ZSTD_SEQ_HOOK_H

/* cdbg-builder patch to the vendored zstd decompressor: expose the LZ parse.
 *
 * zstd decompression executes a stream of sequences, each "copy litLength
 * literal bytes, then copy matchLength bytes from offset bytes back in the
 * decompressed stream". That IS the LZ77 parse of the input: a match of
 * length L >= k means those L decompressed bytes are byte-identical to an
 * earlier region, which cdbg-builder can exploit to skip re-computing the
 * super-k-mer decomposition of repeated genome regions.
 *
 * The hook fires from ZSTD_decodeSequence(), i.e. once per sequence in
 * stream order (all decode paths -- default, split-lit-buffer and the
 * long-offset prefetch pipeline -- decode sequences in output order, only
 * the match EXECUTION is pipelined). The callback receives the sequence as
 * decoded; the caller accumulates output positions by litLength+matchLength.
 *
 * Thread model: the hook is per-process global (set once before decoding,
 * single decoder thread), matching cdbg-builder's one-demuxer design.
 */

#include <stddef.h>

#if defined(__cplusplus)
extern "C" {
#endif

typedef void (*ZSTD_seqHookFn)(void* ctx, size_t litLength, size_t matchLength, size_t offset);

extern ZSTD_seqHookFn g_zstd_seq_hook;
extern void* g_zstd_seq_hook_ctx;

#if defined(__cplusplus)
}
#endif

#endif /* ZSTD_SEQ_HOOK_H */
