cmake_minimum_required(VERSION 3.13)
project(cdbg-builder C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release")
endif ()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# k-mer integer width. Default OFF -> uint64_t -> k <= 31 (cheaper 64-bit ops,
# half the memory in k-mer-keyed structures). ON -> __uint128_t -> k <= 63.
option(CDBG_LARGE_K "Use 128-bit k-mers to allow k up to 63 (default: 64-bit, k up to 31)" OFF)
if (CDBG_LARGE_K)
    add_compile_definitions(CDBG_LARGE_K)
    message(STATUS "k-mer width: 128-bit (k <= 63)")
else ()
    message(STATUS "k-mer width: 64-bit (k <= 31); -DCDBG_LARGE_K=ON for k <= 63")
endif ()

if (UNIX AND (CMAKE_HOST_SYSTEM_PROCESSOR STREQUAL "x86_64"))
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native -mno-avx512f")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mbmi2 -msse4.2 -mpopcnt")
endif ()

if (UNIX)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -ggdb")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -Wno-missing-braces -Wno-unknown-attributes -Wno-unused-function")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pthread")
endif ()

# bits library (header-only). It bundles essentials as a sub-submodule.
set(BITS_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/bits/include)
set(ESSENTIALS_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/bits/external/essentials/include)
set(CMD_LINE_PARSER_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/cmd_line_parser/include)
set(LZ4_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/lz4/lib)

if (NOT EXISTS ${BITS_INCLUDE_DIR})
    message(FATAL_ERROR
            "external/bits is missing.\n"
            "Run: git submodule update --init --recursive")
endif ()
if (NOT EXISTS ${CMD_LINE_PARSER_INCLUDE_DIR})
    message(FATAL_ERROR
            "external/cmd_line_parser is missing.\n"
            "Run: git submodule update --init --recursive")
endif ()
if (NOT EXISTS ${LZ4_DIR}/lz4frame.h)
    message(FATAL_ERROR
            "external/lz4 is missing.\n"
            "Run: git submodule update --init --recursive")
endif ()

# Our own include/ goes FIRST so a bare "util.hpp" / "kmer.hpp" resolves to
# ours, not external/bits/include/util.hpp. Safe because every external
# consumer of bits' "util.hpp" lives inside bits/include/ itself, where the
# compiler's same-directory rule resolves it before any -I path.
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${BITS_INCLUDE_DIR})
include_directories(${ESSENTIALS_INCLUDE_DIR})
include_directories(${CMD_LINE_PARSER_INCLUDE_DIR})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/external)
include_directories(${LZ4_DIR})

# LZ4 (used for intermediate bucket file compression). We only need the
# block API (LZ4_compress_default / LZ4_decompress_safe), so the static
# library is just lz4.c -- no frame, no HC, no xxhash. Custom per-spill
# framing is handled in bucket_io.hpp.
add_library(lz4_static STATIC
        ${LZ4_DIR}/lz4.c
)
set_target_properties(lz4_static PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(lz4_static PUBLIC ${LZ4_DIR})

# zlib (system): streaming gzip decompression for FASTA/FASTQ input
# (seq_reader.hpp reads via gzread so per-reader memory stays bounded
# regardless of file size -- see that header for the rationale).
find_package(ZLIB REQUIRED)

# zstd (system): streaming decode of pangenome collection archives (-a: a
# tar of plain FASTAs jointly compressed with zstd long-range matching; see
# archive_reader.hpp). ON by default; disable only when libzstd is
# unavailable -- the -a input mode then errors out at runtime.
option(CDBG_WITH_ZSTD "Enable tar.zst pangenome archive input (-a); needs libzstd" ON)
if (CDBG_WITH_ZSTD)
    find_path(ZSTD_INCLUDE_DIR zstd.h)
    find_library(ZSTD_LIBRARY zstd)
    if (NOT ZSTD_INCLUDE_DIR OR NOT ZSTD_LIBRARY)
        message(FATAL_ERROR
                "libzstd not found (needed for the tar.zst archive input mode).\n"
                "Install it (e.g. apt install libzstd-dev) or configure with "
                "-DCDBG_WITH_ZSTD=OFF.")
    endif ()
    add_compile_definitions(CDBG_WITH_ZSTD)
    include_directories(${ZSTD_INCLUDE_DIR})
    message(STATUS "zstd: ${ZSTD_LIBRARY} (tar.zst archive input enabled)")
else ()
    message(STATUS "zstd: disabled (-DCDBG_WITH_ZSTD=OFF); -a archive input unavailable")
endif ()

find_package(Threads REQUIRED)

add_executable(cdbg-build src/main.cpp
        include/stream.hpp)
target_link_libraries(cdbg-build PRIVATE Threads::Threads lz4_static ZLIB::ZLIB)
if (CDBG_WITH_ZSTD)
    target_link_libraries(cdbg-build PRIVATE ${ZSTD_LIBRARY})
endif ()

# Vendored zstd DECOMPRESSOR (external/zstd-dec, from zstd v1.5.6, BSD) with
# one patch: a per-sequence hook (zstd_seq_hook.h) that surfaces the LZ parse
# (litLength, matchLength, offset) while decoding. The system libzstd cannot
# expose this. Used by cdbg-archive-stats (and, later, by the LZ-replay
# ingest). Built as a separate static lib; do NOT link it into a binary that
# also links the system libzstd (duplicate symbols).
add_library(zstd_dec_hooked STATIC
        external/zstd-dec/common/debug.c
        external/zstd-dec/common/entropy_common.c
        external/zstd-dec/common/error_private.c
        external/zstd-dec/common/fse_decompress.c
        external/zstd-dec/common/xxhash.c
        external/zstd-dec/common/zstd_common.c
        external/zstd-dec/decompress/huf_decompress.c
        external/zstd-dec/decompress/zstd_ddict.c
        external/zstd-dec/decompress/zstd_decompress.c
        external/zstd-dec/decompress/zstd_decompress_block.c
)
# Skip the x86-64 Huffman assembly: it needs enable_language(ASM) and buys
# little for our use; the C path with BMI2 is close enough.
target_compile_definitions(zstd_dec_hooked PRIVATE ZSTD_DISABLE_ASM)
set_target_properties(zstd_dec_hooked PROPERTIES POSITION_INDEPENDENT_CODE ON)

# LZ-match coverage analyzer for pangenome archives (no zlib/lz4/zstd-system
# dependencies; links only the hooked decoder).
add_executable(cdbg-archive-stats src/archive_stats.cpp)
target_link_libraries(cdbg-archive-stats PRIVATE zstd_dec_hooked)

# Per-phase correctness / scaling tests on synthetic data.
option(CDGB_BUILD_TESTS "Build the per-phase test executables" ON)
if (CDGB_BUILD_TESTS)
    add_subdirectory(test)
endif ()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ flags: ${CMAKE_CXX_FLAGS}")

# ==============================================================================
# Expose cdbg-builder as a reusable interface target for external projects
# ==============================================================================
add_library(cdbg_builder_headers INTERFACE)

# Propagate all required include directories to whoever links against this target
target_include_directories(cdbg_builder_headers INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/external>
        $<BUILD_INTERFACE:${CMD_LINE_PARSER_INCLUDE_DIR}>
        $<BUILD_INTERFACE:${LZ4_DIR}>
        $<BUILD_INTERFACE:${LIBDEFLATE_DIR}>
)

# Propagate downstream dependencies automatically
target_link_libraries(cdbg_builder_headers INTERFACE
        Threads::Threads
        lz4_static
        ZLIB::ZLIB
)
if (CDBG_WITH_ZSTD)
    target_compile_definitions(cdbg_builder_headers INTERFACE CDBG_WITH_ZSTD)
    target_include_directories(cdbg_builder_headers INTERFACE ${ZSTD_INCLUDE_DIR})
    target_link_libraries(cdbg_builder_headers INTERFACE ${ZSTD_LIBRARY})
endif ()
