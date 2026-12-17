# Fuzz targets for the input readers and the alignment entry points.
#
# Always built: fuzz_<target>_replay, which runs a target over the regression
# corpus in corpus/<target>/ (every input that once crashed Kalign, plus
# seeds). ctest runs these; in the ASAN build type a memory error fails them.
#
# With -DKALIGN_FUZZ=ON (clang with libFuzzer, see the top-level
# CMakeLists.txt) also fuzz_<target>, the libFuzzer binaries. Example:
#   cmake -DKALIGN_FUZZ=ON -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ ..
#   make fuzz_read
#   mkdir -p new && ./tests/fuzz/fuzz_read new ../tests/fuzz/corpus/read -max_total_time=300
# See tests/fuzz/README.md.

set(KALIGN_FUZZ_TARGETS read align arr add)

foreach(t IN LISTS KALIGN_FUZZ_TARGETS)
  add_executable(fuzz_${t}_replay fuzz_${t}.c fuzz_replay_main.c)
  target_include_directories(fuzz_${t}_replay PRIVATE ${PROJECT_SOURCE_DIR}/lib/src)
  target_link_libraries(fuzz_${t}_replay tldevel ${PROJECT_NAME}_static)

  add_test(
    NAME kalign_fuzz_corpus_${t}
    COMMAND fuzz_${t}_replay ${CMAKE_CURRENT_SOURCE_DIR}/corpus/${t}
    )
  set_tests_properties(kalign_fuzz_corpus_${t} PROPERTIES TIMEOUT 300)

  if(KALIGN_FUZZ)
    add_executable(fuzz_${t} fuzz_${t}.c)
    target_include_directories(fuzz_${t} PRIVATE ${PROJECT_SOURCE_DIR}/lib/src)
    target_link_libraries(fuzz_${t} tldevel ${PROJECT_NAME}_static)
    target_link_options(fuzz_${t} PRIVATE -fsanitize=fuzzer)
  endif()
endforeach()
