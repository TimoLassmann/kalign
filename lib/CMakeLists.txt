cmake_minimum_required(VERSION 3.18)

if(NOT KALIGN_PACKAGE_NAME)
  set(KALIGN_PACKAGE_NAME ${PROJECT_NAME})
endif()

if(NOT KALIGN_PACKAGE_VERSION)
  set(KALIGN_PACKAGE_VERSION ${KALIGN_LIBRARY_VERSION_STRING})
endif()

set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fPIC")


configure_file ("${CMAKE_CURRENT_SOURCE_DIR}/src/version.h.in" "version.h")


set(source_files
  src/test.c
  src/tldevel.c
  src/tlmisc.c
  src/tlrng.c
  src/esl_stopwatch.c
  src/msa_alloc.c
  src/msa_op.c
  src/msa_io.c
  src/msa_misc.c
  src/msa_check.c
  src/msa_cmp.c
  src/msa_sort.c
  src/alphabet.c

  src/task.c

  src/bisectingKmeans.c
  src/sl_tree.c
  src/aln_gapmodel.c
  src/sequence_distance.c
  src/bpm.c
  src/euclidean_dist.c
  src/pick_anchor.c
  
  src/aln_wrap.c
  src/aln_apair_dist.c
  src/guide_dist.c
  src/aln_add.c

  src/aln_param.c
  src/aln_run.c
  src/aln_mem.c
  src/aln_setup.c
  src/aln_controller.c
  src/aln_wave.c
  src/aln_seqseq.c
  src/aln_seqprofile.c
  src/aln_profileprofile.c
  src/aln_refine.c
  src/aln_vsm.c
  src/sp_score.c
  src/weave_alignment.c
  src/poar.c
  src/consensus_msa.c
  src/consensus_fill.c
  src/anchor_consistency.c
  src/msa_consistency.c
  src/ensemble.c
  src/threadpool/threadpool.c
  src/tl_scratch.c
  src/kalign_simd.c
  )

add_library(${PROJECT_NAME}_OBJ OBJECT ${source_files})
# the member gap model's scalar and wavefront kernels must round identically on every platform
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  set_source_files_properties(src/aln_gapmodel.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
  # the plain and the AVX2 Euclidean distance must round identically (no fused multiply-add)
  set_source_files_properties(src/euclidean_dist.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
  # x86-64: nothing in the library may fuse a multiply and an add. The default
  # build has no FMA, but -march=x86-64-v3 or -march=native in CFLAGS switch it
  # on, and the plain DP kernels would then round differently from the AVX2
  # kernels and from the default build. (Arm keeps the compiler default: its
  # plain and NEON kernels are both fused.)
  include(CheckCSourceCompiles)
  check_c_source_compiles("
#if !defined(__x86_64__)
#error not x86-64
#endif
int main(void){ return 0; }" KALIGN_TARGET_IS_X86_64)
  if(KALIGN_TARGET_IS_X86_64)
    target_compile_options(${PROJECT_NAME}_OBJ PRIVATE -ffp-contract=off)
  endif()
endif()

target_link_libraries(${PROJECT_NAME}_OBJ PRIVATE Threads::Threads)

target_include_directories(${PROJECT_NAME}_OBJ
  PRIVATE
  ${CMAKE_CURRENT_BINARY_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/src/threadpool
  )

target_compile_definitions(${PROJECT_NAME}_OBJ PRIVATE KALIGN_PACKAGE_VERSION=\"${KALIGN_PACKAGE_VERSION}\")

add_library(${PROJECT_NAME})
add_library(${NAMESPACE_NAME}::${PROJECT_NAME} ALIAS ${PROJECT_NAME})



generate_export_header(${PROJECT_NAME}
  EXPORT_FILE_NAME ${PROJECT_NAME}/${PROJECT_NAME}_export.h
  )

set(public_header_files
  ${CMAKE_CURRENT_SOURCE_DIR}/include/kalign/kalign.h
  ${CMAKE_CURRENT_SOURCE_DIR}/include/kalign/kalign_config.h
  ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}/${PROJECT_NAME}_export.h
  #${CMAKE_CURRENT_SOURCE_DIR}/${PROJECT_NAME}/${PROJECT_NAME}_export.h
  )

set_target_properties(${PROJECT_NAME} PROPERTIES
  LANGUAGES C
  CXX_STANDARD 11
  CXX_STANDARD_REQUIRED ON
  CXX_EXTENSIONS OFF
  VERSION ${KALIGN_LIBRARY_VERSION_STRING}
  SOVERSION ${KALIGN_LIBRARY_SOVERSION}
  # macOS: keep the dylib's current version >= its compatibility version
  # (SOVERSION is decoupled from the project major version).
  MACHO_COMPATIBILITY_VERSION ${KALIGN_LIBRARY_SOVERSION}.0.0
  MACHO_CURRENT_VERSION ${KALIGN_LIBRARY_SOVERSION}.${KALIGN_LIBRARY_VERSION_MINOR}.${KALIGN_LIBRARY_VERSION_PATCH}
  PUBLIC_HEADER "${public_header_files}"
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN 1
  )

target_sources(${PROJECT_NAME}
  PRIVATE
  ${public_header_files}
  $<TARGET_OBJECTS:${PROJECT_NAME}_OBJ>        
  )

# Define headers for this library. PUBLIC headers are used for
# compiling the library, and will be added to consumers' build
# paths.
target_include_directories(${PROJECT_NAME}
  PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>  
  )

target_include_directories(${PROJECT_NAME}
  PRIVATE
  src
  
  )

target_link_libraries(${PROJECT_NAME} PRIVATE m)

target_link_libraries(${PROJECT_NAME} PRIVATE Threads::Threads)

add_library(${PROJECT_NAME}_static STATIC
  ${public_header_files}
  $<TARGET_OBJECTS:${PROJECT_NAME}_OBJ>        
  )

set_target_properties(${PROJECT_NAME}_static PROPERTIES
  LANGUAGES C
  CXX_STANDARD 11
  CXX_STANDARD_REQUIRED ON
  CXX_EXTENSIONS OFF
  VERSION ${KALIGN_LIBRARY_VERSION_STRING}
  SOVERSION ${KALIGN_LIBRARY_SOVERSION}
  PUBLIC_HEADER "${public_header_files}"
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN 1
  )

target_include_directories(${PROJECT_NAME}_static
  PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>  
  )

target_include_directories(${PROJECT_NAME}_static
  PRIVATE
  src
  )

target_link_libraries(${PROJECT_NAME}_static PRIVATE m)

target_link_libraries(${PROJECT_NAME}_static PRIVATE Threads::Threads)


add_library(tldevel STATIC
  src/tldevel.c
  src/tlmisc.c
  src/tlrng.c
  src/esl_stopwatch.c
  )

target_include_directories(tldevel 
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src
  )
target_link_libraries(tldevel PRIVATE m)
# x86-64: as for the library above (tlrng.c draws the k-means noise; a fused
# multiply-add there would change the guide tree of a -march=native build)
if(KALIGN_TARGET_IS_X86_64)
  target_compile_options(tldevel PRIVATE -ffp-contract=off)
endif()

# adjust this path depending where cmake searches for the target files
set(ConfigPackageLocation "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}")

# 'make install' to the correct locations (provided by GNUInstallDirs).
install(TARGETS ${PROJECT_NAME}
  EXPORT ${PROJECT_NAME}Targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Library
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Library
    
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Library
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${PROJECT_NAME} COMPONENT Development
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  )

install(EXPORT ${PROJECT_NAME}Targets
  FILE
    ${PROJECT_NAME}Targets.cmake
  NAMESPACE
    ${NAMESPACE_NAME}::
  DESTINATION
    ${ConfigPackageLocation}
  COMPONENT
    Development
)

configure_package_config_file(
    ${PROJECT_NAME}Config.cmake.in
    ${PROJECT_NAME}Config.cmake
    INSTALL_DESTINATION "${ConfigPackageLocation}"
    PATH_VARS CMAKE_INSTALL_PREFIX
    )
  
write_basic_package_version_file(
    ${PROJECT_NAME}ConfigVersion.cmake
    VERSION ${KALIGN_LIBRARY_VERSION_STRING}
    COMPATIBILITY AnyNewerVersion
    )

install(
  FILES
    "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake"
  DESTINATION
    ${ConfigPackageLocation}
  COMPONENT
    Development
)


# unit tests of single source files: only when Kalign is the top-level project
if(NOT KALIGN_IS_TOP_LEVEL)
  return()
endif()

add_executable(bpm_utest
  src/tldevel.c
  src/tlrng.c
  src/esl_stopwatch.c
  src/alphabet.c
  src/bpm.c
  src/bpm_test.c
  src/kalign_simd.c
  
  
  )
target_link_libraries(bpm_utest PRIVATE m)

add_test(
  NAME bpm_utest
  COMMAND bpm_utest
  )

add_executable(alphabet_utest
  src/tldevel.c
  src/alphabet.c   
  )

set_target_properties(alphabet_utest PROPERTIES COMPILE_FLAGS "-DUTEST_ALPHABET")
add_test(
  NAME alphabet_utest
  COMMAND alphabet_utest
  )
   
add_executable(edist_utest
  src/tldevel.c
  src/tlrng.c
  src/esl_stopwatch.c
  src/euclidean_dist.c
  src/kalign_simd.c
  )


target_link_libraries(edist_utest PRIVATE m)
set_target_properties(edist_utest PROPERTIES COMPILE_FLAGS "-DUTEST_EDIST")
add_test(
  NAME edist_utest
  COMMAND edist_utest
  )


add_executable(task_utest
  src/tldevel.c
  src/tlrng.c
  src/task.c  
  )


target_link_libraries(task_utest PRIVATE m)
set_target_properties(task_utest PROPERTIES COMPILE_FLAGS "-DTASKWRITETEST")
add_test(
  NAME task_utest
  COMMAND task_utest
  )