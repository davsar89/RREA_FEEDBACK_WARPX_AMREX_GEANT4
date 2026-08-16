cmake_minimum_required(VERSION 3.23)

project(RreaAmrexFieldSolver LANGUAGES C CXX)

include(GNUInstallDirs)

if(NOT TARGET AMReX::amrex)
    find_package(AMReX REQUIRED)
endif()

option(
    RREA_AMREX_ENABLE_IPO
    "Build the standalone RREA library/probes with interprocedural optimization"
    OFF
)
if(RREA_AMREX_ENABLE_IPO)
    # CMP0138 makes CheckIPOSupported exercise the caller's actual compiler
    # flags (notably the OLIVIA -pthread contract) when the running CMake knows
    # that policy.  CMake 3.23 remains supported for non-IPO/local builds.
    if(POLICY CMP0138)
        cmake_policy(SET CMP0138 NEW)
    endif()
    include(CheckIPOSupported)
    check_ipo_supported(
        RESULT RREA_AMREX_IPO_SUPPORTED
        OUTPUT RREA_AMREX_IPO_DIAGNOSTIC
        LANGUAGES CXX
    )
    if(NOT RREA_AMREX_IPO_SUPPORTED)
        message(FATAL_ERROR
            "RREA_AMREX_ENABLE_IPO=ON but compiler IPO is unavailable: "
            "${RREA_AMREX_IPO_DIAGNOSTIC}")
    endif()
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    message(STATUS
        "RREA IPO enabled with ${CMAKE_CXX_COMPILER_ID} "
        "${CMAKE_CXX_COMPILER_VERSION}; compiler-ar=${CMAKE_CXX_COMPILER_AR}; "
        "compiler-ranlib=${CMAKE_CXX_COMPILER_RANLIB}")
endif()

function(rrea_require_target_ipo target_name)
    if(NOT RREA_AMREX_ENABLE_IPO)
        return()
    endif()
    get_target_property(rrea_target_ipo "${target_name}" INTERPROCEDURAL_OPTIMIZATION)
    if(NOT rrea_target_ipo)
        message(FATAL_ERROR
            "RREA_AMREX_ENABLE_IPO=ON but target ${target_name} did not inherit IPO")
    endif()
    message(STATUS "RREA IPO target enabled: ${target_name}")
endfunction()

add_library(rrea_amrex_field_solver STATIC
    src/ConductivityPoissonSolver.cpp
    src/RreaAltitudeProfile.cpp
    src/RreaEventAccumulator.cpp
    src/RreaFieldInitializer.cpp
    src/RreaAmrexAdvance.cpp
    src/RreaDebugOptions.cpp
    src/RreaInteractionTables.cpp
    src/RreaTransportPath.cpp
    src/RreaSeedSchedule.cpp
    src/LowEnergyFluidState.cpp
    src/LowEnergyFluidFaceTransport.cpp
)

target_include_directories(rrea_amrex_field_solver
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(rrea_amrex_field_solver
    PUBLIC
        AMReX::amrex
)

target_compile_features(rrea_amrex_field_solver PUBLIC cxx_std_17)
set_target_properties(rrea_amrex_field_solver PROPERTIES POSITION_INDEPENDENT_CODE ON)
rrea_require_target_ipo(rrea_amrex_field_solver)

target_compile_definitions(rrea_amrex_field_solver
    PUBLIC
        RREA_AMREX_FIELD_SOLVER=1
)

option(RREA_AMREX_BUILD_TESTS "Build lightweight RREA AMReX smoke tests" OFF)
option(RREA_AMREX_INSTALL "Install the RREA AMReX overlay library" ON)

if(RREA_AMREX_BUILD_TESTS)
    # Register the smokes with ctest. Before this they were build-only targets
    # that nothing invoked -- not CMake, not a script, not the cluster launchers
    # -- so they protected the code only when a human remembered to run them by
    # hand. That is how a sampler with a 40x error shipped.
    enable_testing()

    set(RREA_SMOKE_MANIFEST
        "${CMAKE_CURRENT_SOURCE_DIR}/../rrea_transport_tables/schema6/production/manifest.json"
        CACHE FILEPATH
        "Frozen schema-6 manifest handed to the smokes that load transport tables")

    # These two read the manifest from argv[1]; every other smoke takes no
    # arguments and treats an unexpected one as a usage error.
    set(RREA_MANIFEST_SMOKES
        rrea_interaction_tables_smoke
        rrea_scattering_sampler_smoke
    )

    # Every smoke has the same shape: one translation unit, the overlay include
    # path, and the solver library.
    function(rrea_add_smoke name)
        add_executable(${name} ${ARGN})
        target_include_directories(${name}
            PRIVATE
                ${CMAKE_CURRENT_SOURCE_DIR}/warpx_overlay/Source/Rrea
        )
        target_link_libraries(${name}
            PRIVATE
                rrea_amrex_field_solver
        )
        target_compile_features(${name} PRIVATE cxx_std_17)
        if(${name} IN_LIST RREA_MANIFEST_SMOKES)
            add_test(NAME ${name} COMMAND ${name} "${RREA_SMOKE_MANIFEST}")
        else()
            add_test(NAME ${name} COMMAND ${name})
        endif()
    endfunction()

    rrea_add_smoke(rrea_seed_schedule_smoke src/RreaSeedScheduleSmoke.cpp)
    rrea_add_smoke(rrea_interaction_tables_smoke src/RreaInteractionTablesSmoke.cpp)
    rrea_add_smoke(rrea_pair_empirical_contract_smoke src/RreaPairEmpiricalContractSmoke.cpp)
    rrea_add_smoke(rrea_transport_path_smoke src/RreaTransportPathSmoke.cpp)
    rrea_add_smoke(rrea_gauss_legendre8_smoke src/RreaGaussLegendre8Smoke.cpp)
    rrea_add_smoke(rrea_altitude_profile_smoke src/RreaAltitudeProfileSmoke.cpp)
    rrea_add_smoke(rrea_field_gather_stencil_smoke src/RreaFieldGatherStencilSmoke.cpp)
    rrea_add_smoke(rrea_field_handoff_smoke src/RreaFieldHandoffSmoke.cpp)
    rrea_add_smoke(rrea_secondary_group_smoke src/RreaSecondaryGroupSmoke.cpp)
    rrea_add_smoke(rrea_transport_work_graph_smoke
        warpx_overlay/Source/Rrea/RreaTransportWorkGraphSmoke.cpp)
    rrea_add_smoke(rrea_charged_interleave_smoke
        warpx_overlay/Source/Rrea/RreaChargedInterleaveSmoke.cpp)
    rrea_add_smoke(rrea_low_energy_fluid_smoke src/LowEnergyFluidStateSmoke.cpp)
    rrea_add_smoke(rrea_conductivity_poisson_smoke src/ConductivityPoissonSolverSmoke.cpp)
    rrea_add_smoke(rrea_periodic_conductivity_poisson_smoke
        src/PeriodicConductivityPoissonSmoke.cpp)
    rrea_add_smoke(rrea_amrex_advance_smoke src/RreaAmrexAdvanceSmoke.cpp)
    rrea_add_smoke(rrea_scattering_sampler_smoke src/RreaScatteringSamplerSmoke.cpp)
    rrea_add_smoke(rrea_event_accumulator_smoke src/RreaEventAccumulatorSmoke.cpp)

    # A CLI printer rather than a test: it asserts nothing, so it is built and
    # carries the representative IPO check but is never registered with ctest.
    add_executable(rrea_interaction_table_probe src/RreaInteractionTableProbe.cpp)
    target_link_libraries(rrea_interaction_table_probe
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_interaction_table_probe PRIVATE cxx_std_17)
    rrea_require_target_ipo(rrea_interaction_table_probe)

    # Compiles the WarpX-overlay counter RNG directly; deliberately standalone
    # (no AMReX dependency) so the stream pins run anywhere.
    add_executable(rrea_rng_endpoint_smoke
        src/RreaRngEndpointSmoke.cpp
        warpx_overlay/Source/Rrea/RreaRng.cpp
    )
    target_include_directories(rrea_rng_endpoint_smoke
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/warpx_overlay/Source/Rrea
            # RreaUniformStream is header-only, so pinning it here keeps this
            # target free of the AMReX dependency.
            ${CMAKE_CURRENT_SOURCE_DIR}/include
    )
    target_compile_features(rrea_rng_endpoint_smoke PRIVATE cxx_std_17)
    add_test(NAME rrea_rng_endpoint_smoke COMMAND rrea_rng_endpoint_smoke)

    # Checkpoint JSON scanners: standalone (no AMReX) like the RNG endpoint
    # smoke, so the restart-gate parser pins run anywhere.
    add_executable(rrea_checkpoint_json_smoke src/RreaCheckpointJsonSmoke.cpp)
    target_include_directories(rrea_checkpoint_json_smoke
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/warpx_overlay/Source/Rrea
    )
    target_compile_features(rrea_checkpoint_json_smoke PRIVATE cxx_std_17)
    add_test(NAME rrea_checkpoint_json_smoke COMMAND rrea_checkpoint_json_smoke)

    # Rank-count fold behind the restart-epoch escalation: standalone (no
    # AMReX) like the JSON smoke, so the fold arithmetic pins run anywhere.
    add_executable(rrea_checkpoint_relayout_smoke src/RreaCheckpointRelayoutSmoke.cpp)
    target_include_directories(rrea_checkpoint_relayout_smoke
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/warpx_overlay/Source/Rrea
    )
    target_compile_features(rrea_checkpoint_relayout_smoke PRIVATE cxx_std_17)
    add_test(NAME rrea_checkpoint_relayout_smoke COMMAND rrea_checkpoint_relayout_smoke)
endif()

if(RREA_AMREX_INSTALL)
    install(
        TARGETS rrea_amrex_field_solver
        EXPORT RreaAmrexFieldSolverTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )

    install(
        DIRECTORY include/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    )

    install(
        EXPORT RreaAmrexFieldSolverTargets
        NAMESPACE rrea::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RreaAmrexFieldSolver
    )
endif()
