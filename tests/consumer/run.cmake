# Build and run tests/consumer against an installed Kalign (find_package) and
# against its source tree (add_subdirectory).
function(run)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE out)
  if(NOT rc EQUAL 0)
    string(REPLACE ";" " " cmd "${ARGN}")
    message(FATAL_ERROR "failed: ${cmd}\n${out}")
  endif()
endfunction()

file(REMOVE_RECURSE "${WORK}")
if(NOT CONFIG)
  set(CONFIG Release)
endif()
set(common -S "${CMAKE_CURRENT_LIST_DIR}" "-DCMAKE_C_COMPILER=${CC}" "-DCMAKE_C_FLAGS=${CFLAGS}" "-DCMAKE_BUILD_TYPE=${CONFIG}")

run("${CMAKE_COMMAND}" --install "${BUILD}" --config "${CONFIG}" --prefix "${WORK}/prefix")
run("${CMAKE_COMMAND}" ${common} -B "${WORK}/installed" "-DCMAKE_PREFIX_PATH=${WORK}/prefix")
run("${CMAKE_COMMAND}" --build "${WORK}/installed" --config "${CONFIG}")
run("${WORK}/installed/consumer")

run("${CMAKE_COMMAND}" ${common} -B "${WORK}/subdir" "-DKALIGN_SOURCE=${SOURCE}")
run("${CMAKE_COMMAND}" --build "${WORK}/subdir" --config "${CONFIG}" --target consumer --parallel 4)
run("${WORK}/subdir/consumer")
