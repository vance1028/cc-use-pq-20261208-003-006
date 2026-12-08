# Switch a completed coarse-grid phase to a finer grid and keep replaying.
cmake_minimum_required(VERSION 3.16)
file(REMOVE_RECURSE "${ROOT}")
file(MAKE_DIRECTORY "${ROOT}")

function(replay)
    execute_process(COMMAND "${PROGRAM}" ${ARGN}
        RESULT_VARIABLE code OUTPUT_VARIABLE result ERROR_VARIABLE failure)
    if(NOT code EQUAL 0)
        message(FATAL_ERROR "Replay failed: ${failure}")
    endif()
    set(result "${result}" PARENT_SCOPE)
endfunction()

# Coarse screening run stops after the first phase.
replay("${COARSE}" --output "${ROOT}/coarse" --stop-after ramp)
if(NOT result MATCHES "completed_phases=1 time_ms=8000 cells=384")
    message(FATAL_ERROR "Unexpected coarse boundary: ${result}")
endif()

# The coarse checkpoint does not belong to the fine plan on its own.
execute_process(COMMAND "${PROGRAM}" "${FINE}" --output "${ROOT}/wrong"
    --resume "${ROOT}/coarse/checkpoint.txt"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "different plan")
    message(FATAL_ERROR "A foreign checkpoint was accepted without migration")
endif()

# Migration requires a checkpoint to migrate from.
execute_process(COMMAND "${PROGRAM}" "${FINE}" --output "${ROOT}/lonely" --migrate "${COARSE}"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 2 OR NOT failure MATCHES "requires --resume")
    message(FATAL_ERROR "--migrate without --resume was not rejected")
endif()

# Remap onto the fine mesh and continue through the next phase.
replay("${FINE}" --output "${ROOT}/migrated" --migrate "${COARSE}"
    --resume "${ROOT}/coarse/checkpoint.txt" --stop-after hold)
if(NOT result MATCHES "completed_phases=2 time_ms=27500 cells=1536")
    message(FATAL_ERROR "Unexpected migrated boundary: ${result}")
endif()

# Resume the migrated checkpoint on the fine plan and finish the calendar.
replay("${FINE}" --output "${ROOT}/finished" --resume "${ROOT}/migrated/checkpoint.txt")
if(NOT result MATCHES "completed_phases=3 time_ms=49500 cells=1536")
    message(FATAL_ERROR "Unexpected finished boundary: ${result}")
endif()

# Old phases keep the coarse mesh interpretation, new phases use the fine mesh.
file(READ "${ROOT}/finished/summary.csv" summary)
if(NOT summary MATCHES "ramp,0,8000,pack,6," OR NOT summary MATCHES ",24x16")
    message(FATAL_ERROR "Coarse-era hotspot lost its original grid")
endif()
if(NOT summary MATCHES "hold,8000,27500,pack,13," OR NOT summary MATCHES ",48x32")
    message(FATAL_ERROR "Fine-era hotspot did not use the new grid")
endif()
file(READ "${ROOT}/finished/migration.csv" migration)
if(NOT migration MATCHES "24x16,48x32,1,pack," OR NOT migration MATCHES "24x16,48x32,1,case,")
    message(FATAL_ERROR "Migration audit is missing per-zone inventory errors")
endif()

# A plan that changes the specimen dimensions is rejected.
file(READ "${FINE}" fine_text)
string(REPLACE "mesh 48 32 0.48 0.32 0.03" "mesh 48 32 0.96 0.32 0.03" stretched "${fine_text}")
file(WRITE "${ROOT}/stretched.plan" "${stretched}")
execute_process(COMMAND "${PROGRAM}" "${ROOT}/stretched.plan" --output "${ROOT}/bad-size"
    --migrate "${COARSE}" --resume "${ROOT}/coarse/checkpoint.txt"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "specimen dimensions" OR EXISTS "${ROOT}/bad-size")
    message(FATAL_ERROR "A dimension change was not rejected")
endif()

# A zone whose physical coverage cannot align with the coarse grid is rejected.
string(REPLACE "zone pack 0 36 0 32" "zone pack 0 35 0 32" shifted "${fine_text}")
string(REPLACE "zone case 36 48 0 32" "zone case 35 48 0 32" shifted "${shifted}")
file(WRITE "${ROOT}/shifted.plan" "${shifted}")
execute_process(COMMAND "${PROGRAM}" "${ROOT}/shifted.plan" --output "${ROOT}/bad-zone"
    --migrate "${COARSE}" --resume "${ROOT}/coarse/checkpoint.txt"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "physical coverage of zone pack" OR EXISTS "${ROOT}/bad-zone")
    message(FATAL_ERROR "An unalignable zone change was not rejected")
endif()
