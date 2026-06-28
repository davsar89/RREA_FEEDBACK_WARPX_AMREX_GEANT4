cmake_minimum_required(VERSION 3.23)

project(GourbinAmrexFieldSolver LANGUAGES C CXX)

include(GNUInstallDirs)

if(NOT TARGET AMReX::amrex)
    find_package(AMReX REQUIRED)
endif()

add_library(gourbin_amrex_field_solver STATIC
    src/ConductivityPoissonSolver.cpp
    src/GourbinAltitudeProfile.cpp
    src/GourbinEventAccumulator.cpp
    src/GourbinFieldInitializer.cpp
    src/GourbinAmrexAdvance.cpp
    src/GourbinDebugOptions.cpp
    src/GourbinInteractionTables.cpp
    src/GourbinSeedSchedule.cpp
    src/LowEnergyFluidState.cpp
)

target_include_directories(gourbin_amrex_field_solver
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(gourbin_amrex_field_solver
    PUBLIC
        AMReX::amrex
)

target_compile_features(gourbin_amrex_field_solver PUBLIC cxx_std_17)
set_target_properties(gourbin_amrex_field_solver PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_compile_definitions(gourbin_amrex_field_solver
    PUBLIC
        GOURBIN_AMREX_FIELD_SOLVER=1
)

option(GOURBIN_AMREX_BUILD_STANDALONE "Build the standalone Gourbin AMReX solver driver" ON)
option(GOURBIN_AMREX_BUILD_TESTS "Build lightweight Gourbin AMReX smoke tests" OFF)
option(GOURBIN_AMREX_INSTALL "Install the standalone Gourbin AMReX overlay package" ON)

if(GOURBIN_AMREX_BUILD_STANDALONE)
    add_executable(gourbin_amrex_standalone
        src/GourbinAmrexStandaloneDriver.cpp
    )
    target_link_libraries(gourbin_amrex_standalone
        PRIVATE
            gourbin_amrex_field_solver
    )
    target_compile_features(gourbin_amrex_standalone PRIVATE cxx_std_17)
    install(
        TARGETS gourbin_amrex_standalone
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
endif()

if(GOURBIN_AMREX_BUILD_TESTS)
    add_executable(gourbin_interaction_tables_smoke
        src/GourbinInteractionTablesSmoke.cpp
    )
    target_link_libraries(gourbin_interaction_tables_smoke
        PRIVATE
            gourbin_amrex_field_solver
    )
    target_compile_features(gourbin_interaction_tables_smoke PRIVATE cxx_std_17)
endif()

if(GOURBIN_AMREX_INSTALL)
    install(
        TARGETS gourbin_amrex_field_solver
        EXPORT GourbinAmrexFieldSolverTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )

    install(
        DIRECTORY include/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    )

    install(
        EXPORT GourbinAmrexFieldSolverTargets
        NAMESPACE gourbin::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GourbinAmrexFieldSolver
    )
endif()
