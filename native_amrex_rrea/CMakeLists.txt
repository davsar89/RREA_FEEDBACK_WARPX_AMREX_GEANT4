cmake_minimum_required(VERSION 3.23)

project(RreaAmrexFieldSolver LANGUAGES C CXX)

include(GNUInstallDirs)

if(NOT TARGET AMReX::amrex)
    find_package(AMReX REQUIRED)
endif()

add_library(rrea_amrex_field_solver STATIC
    src/ConductivityPoissonSolver.cpp
    src/RreaAltitudeProfile.cpp
    src/RreaEventAccumulator.cpp
    src/RreaFieldInitializer.cpp
    src/RreaAmrexAdvance.cpp
    src/RreaDebugOptions.cpp
    src/RreaInteractionTables.cpp
    src/RreaSeedSchedule.cpp
    src/LowEnergyFluidState.cpp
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

target_compile_definitions(rrea_amrex_field_solver
    PUBLIC
        RREA_AMREX_FIELD_SOLVER=1
)

option(RREA_AMREX_BUILD_STANDALONE "Build the standalone RREA AMReX solver driver" ON)
option(RREA_AMREX_BUILD_TESTS "Build lightweight RREA AMReX smoke tests" OFF)
option(RREA_AMREX_INSTALL "Install the standalone RREA AMReX overlay package" ON)

if(RREA_AMREX_BUILD_STANDALONE)
    add_executable(rrea_amrex_standalone
        src/RreaAmrexStandaloneDriver.cpp
    )
    target_link_libraries(rrea_amrex_standalone
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_amrex_standalone PRIVATE cxx_std_17)
    install(
        TARGETS rrea_amrex_standalone
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
endif()

if(RREA_AMREX_BUILD_TESTS)
    add_executable(rrea_interaction_tables_smoke
        src/RreaInteractionTablesSmoke.cpp
    )
    target_link_libraries(rrea_interaction_tables_smoke
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_interaction_tables_smoke PRIVATE cxx_std_17)

    add_executable(rrea_low_energy_fluid_smoke
        src/LowEnergyFluidStateSmoke.cpp
    )
    target_link_libraries(rrea_low_energy_fluid_smoke
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_low_energy_fluid_smoke PRIVATE cxx_std_17)

    add_executable(rrea_conductivity_poisson_smoke
        src/ConductivityPoissonSolverSmoke.cpp
    )
    target_link_libraries(rrea_conductivity_poisson_smoke
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_conductivity_poisson_smoke PRIVATE cxx_std_17)

    add_executable(rrea_scattering_sampler_smoke
        src/RreaScatteringSamplerSmoke.cpp
    )
    target_link_libraries(rrea_scattering_sampler_smoke
        PRIVATE
            rrea_amrex_field_solver
    )
    target_compile_features(rrea_scattering_sampler_smoke PRIVATE cxx_std_17)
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
