# SPDX-License-Identifier: Apache-2.0
set(game "${CMAKE_CURRENT_BINARY_DIR}/${CASE}-${SOLVER}.pg")
if(CASE STREQUAL "MixedCycles")
    file(WRITE "${game}" "parity 4;\n0 0 0 1;\n1 1 1 0;\n2 1 1 3;\n3 2 0 2;\n")
    set(options -t)
    set(expected "Trial 1 k = 2, t = 1 solved 2.*Trial 0 k = 2, t = 1 solved 2")
else()
    message(FATAL_ERROR "Unknown test ${CASE}")
endif()

execute_process(
    COMMAND "${OINK}" --${SOLVER} --no --verify -w -1 ${options} "${game}"
    RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE errors
)
if(NOT result STREQUAL "0" OR NOT output MATCHES "${expected}.*solution verified")
    message(FATAL_ERROR "${CASE} with ${SOLVER} failed (${result}):\n${output}${errors}")
endif()
