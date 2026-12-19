# Test executable. Include dirs (bits, essentials, unordered_dense,
# include/, external/, lz4) are inherited from the parent CMakeLists via
# include_directories(). It links the same static libs the main binary does.

add_executable(test_stitch test_stitch.cpp)
target_link_libraries(test_stitch PRIVATE Threads::Threads lz4_static ZLIB::ZLIB)
target_include_directories(test_stitch PRIVATE ${LIBDEFLATE_DIR})

# Differential test of the LZ-replay splice primitive (emit_super_kmers_range).
add_executable(test_replay_splice test_replay_splice.cpp)
target_link_libraries(test_replay_splice PRIVATE Threads::Threads lz4_static ZLIB::ZLIB)
if (CDBG_WITH_ZSTD)
    target_link_libraries(test_replay_splice PRIVATE ${ZSTD_LIBRARY})
endif ()
