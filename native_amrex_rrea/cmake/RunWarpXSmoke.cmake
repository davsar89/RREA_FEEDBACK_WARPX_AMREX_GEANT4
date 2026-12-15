if(NOT DEFINED WARPX_EXE OR NOT DEFINED INPUT OR NOT DEFINED OUTPUT_DIR
   OR NOT DEFINED WORKING_DIR OR NOT DEFINED PASS_REGEX)
    message(FATAL_ERROR "RunWarpXSmoke.cmake is missing a required argument")
endif()

file(REMOVE_RECURSE "${OUTPUT_DIR}")
file(MAKE_DIRECTORY "${OUTPUT_DIR}")
set(command "${WARPX_EXE}" "${INPUT}" "rrea.output_dir=${OUTPUT_DIR}")
if(RREA_CUDA)
    # Must precede AMReX arena creation, not be set later in a callback.
    # AMReX reserves 3/4 of the card by default; see docs/GPU_PORT.md.
    list(APPEND command "amrex.the_arena_is_managed=1"
                        "amrex.the_arena_init_size=0")
endif()
if(DEFINED MPIEXEC)
    if(NOT DEFINED MPI_NUMPROC_FLAG OR NOT DEFINED MPI_NUMPROCS)
        message(FATAL_ERROR "MPI WarpX smoke is missing rank-count arguments")
    endif()
    list(PREPEND command
        "${MPIEXEC}" "--map-by" ":OVERSUBSCRIBE"
        "${MPI_NUMPROC_FLAG}" "${MPI_NUMPROCS}")
endif()
if(DEFINED TRANSPORT_CONFIG)
    list(APPEND command
        "rrea.interaction_table_config=${TRANSPORT_CONFIG}")
endif()
if(DEFINED SEED_SCHEDULE)
    list(APPEND command
        "rrea.seed_schedule_path=${SEED_SCHEDULE}")
endif()
if(DEFINED EXTRA_ARGS)
    list(APPEND command ${EXTRA_ARGS})
endif()

execute_process(
    COMMAND ${command}
    WORKING_DIRECTORY "${WORKING_DIR}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error)
message("${output}")
if(NOT error STREQUAL "")
    message("${error}")
endif()
if(NOT result EQUAL 0)
    message(FATAL_ERROR "WarpX smoke exited ${result}")
endif()
if(NOT output MATCHES "${PASS_REGEX}")
    message(FATAL_ERROR "WarpX smoke did not emit ${PASS_REGEX}")
endif()
