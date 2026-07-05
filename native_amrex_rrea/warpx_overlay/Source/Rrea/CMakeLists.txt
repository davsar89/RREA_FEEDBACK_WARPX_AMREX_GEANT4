foreach(D IN LISTS WarpX_DIMS)
    warpx_set_suffix_dims(SD ${D})

    target_sources(lib_${SD}
        PRIVATE
            RreaAirInteraction.cpp
            RreaParticleInteraction.cpp
            RreaRng.cpp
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
endforeach()
