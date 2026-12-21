# WarpX intentionally keeps AMReX host-side OpenMP off in CUDA builds, where
# the kinetic transport still runs on the host: thread it independently.
# Do not redefine AMREX_USE_OMP or change AMReX's GPU launch policy.
option(RREA_CUDA_HOST_OMP "Thread the CUDA build's host kinetic transport" ON)
if(WarpX_COMPUTE STREQUAL "CUDA" AND RREA_CUDA_HOST_OMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    separate_arguments(rrea_host_omp_flags NATIVE_COMMAND "${OpenMP_CXX_FLAGS}")
endif()

foreach(D IN LISTS WarpX_DIMS)
    warpx_set_suffix_dims(SD ${D})

    target_sources(lib_${SD}
        PRIVATE
            RreaActualContinuityFixture.cpp
            RreaCouplingCheckpoint.cpp
            RreaCouplingConfig.cpp
            RreaCouplingDiagnostics.cpp
            RreaCouplingPlaneWriter.cpp
            RreaCouplingPopulation.cpp
            RreaCouplingSources.cpp
            RreaCouplingVideoFrame.cpp
            RreaParticleInteraction.cpp
            RreaSecondaryCommit.cpp
            RreaSpeciesTransport.cpp
            RreaWarpXCoupling.cpp
    )

    target_include_directories(lib_${SD}
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}
            ${RREA_AMREX_OVERLAY}/include
    )

    target_link_libraries(lib_${SD}
        PRIVATE
            rrea_amrex_field_solver
    )

    target_compile_definitions(lib_${SD}
        PRIVATE
            WARPX_RREA=1
    )

    if(WarpX_COMPUTE STREQUAL "CUDA" AND RREA_CUDA_HOST_OMP)
        target_link_libraries(lib_${SD} PRIVATE OpenMP::OpenMP_CXX)
        target_compile_definitions(lib_${SD} PRIVATE RREA_USE_HOST_OMP=1)
        foreach(flag IN LISTS rrea_host_omp_flags)
            if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
                target_compile_options(lib_${SD} PRIVATE
                    "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=${flag}>")
            else()
                target_compile_options(lib_${SD} PRIVATE
                    "$<$<COMPILE_LANGUAGE:CUDA>:${flag}>")
            endif()
        endforeach()
    endif()

    # Revisit the target after appending the RREA .cpp sources.
    rrea_configure_gpu_target(lib_${SD})

endforeach()

# Production-executable fixtures: the real app_rz on this repository's decks.
# RREA_SMOKE_CONFIG is the native smokes' transport configuration.
if(RREA_AMREX_BUILD_TESTS)
    set(RREA_PROJECT_ROOT "${RREA_AMREX_OVERLAY}/..")
    # AMReX_CUDA is a plain variable in AMReX's own add_subdirectory scope and
    # is empty here; WarpX_COMPUTE is the cache option that is actually in
    # scope. Without this the CUDA fixtures lose amrex.the_arena_is_managed=1
    # and abort on the hybrid startup guard.
    set(RREA_TEST_CUDA 0)
    if(WarpX_COMPUTE STREQUAL "CUDA")
        set(RREA_TEST_CUDA 1)
    endif()
    # One fixture: app_rz on the deck of cases/rrea/amrex_smoke/<case>, passing
    # when its output matches <pass_regex>; ARGN are further -D arguments of
    # RunWarpXSmoke.cmake, which also owns the output directory.
    function(rrea_add_warpx_smoke name case omp_threads pass_regex)
        add_test(
            NAME ${name}
            COMMAND ${CMAKE_COMMAND}
                "-DWARPX_EXE=$<TARGET_FILE:app_rz>"
                "-DRREA_CUDA=${RREA_TEST_CUDA}"
                "-DINPUT=${RREA_PROJECT_ROOT}/cases/rrea/amrex_smoke/${case}/inputs"
                "-DOUTPUT_DIR=${CMAKE_BINARY_DIR}/rrea_warpx_test/${name}"
                "-DWORKING_DIR=${RREA_PROJECT_ROOT}"
                "-DPASS_REGEX=${pass_regex}"
                ${ARGN}
                -P "${RREA_AMREX_OVERLAY}/cmake/RunWarpXSmoke.cmake"
        )
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${RREA_PROJECT_ROOT}"
            ENVIRONMENT "OMP_NUM_THREADS=${omp_threads}"
            TIMEOUT 120)
    endfunction()

    rrea_add_warpx_smoke(rrea_warpx_actual_continuity actual_continuity 2
        RREA_ACTUAL_CONTINUITY_FIXTURE_PASS)
    rrea_add_warpx_smoke(rrea_warpx_actual_continuity_host_omp4 actual_continuity 1
        RREA_ACTUAL_CONTINUITY_FIXTURE_PASS
        "-DEXTRA_ARGS=rrea.transport_omp_threads=4")
    if(WarpX_MPI AND MPIEXEC_EXECUTABLE)
        rrea_add_warpx_smoke(rrea_warpx_actual_continuity_mpi4 actual_continuity 1
            RREA_ACTUAL_CONTINUITY_FIXTURE_PASS
            "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
            "-DMPI_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
            "-DMPI_NUMPROCS=4")
        set_tests_properties(rrea_warpx_actual_continuity_mpi4 PROPERTIES PROCESSORS 4)
    endif()
    rrea_add_warpx_smoke(rrea_warpx_transport_apply transport_apply 2
        "RREA Maxwell field advance"
        "-DTRANSPORT_CONFIG=${RREA_SMOKE_CONFIG}"
        "-DSEED_SCHEDULE=${RREA_PROJECT_ROOT}/cases/rrea/amrex_smoke/transport_apply/one_seed.csv")
endif()
