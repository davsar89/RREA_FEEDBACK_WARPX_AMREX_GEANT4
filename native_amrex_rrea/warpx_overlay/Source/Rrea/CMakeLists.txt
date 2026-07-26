option(
    RREA_WARPX_BUILD_TRANSPORT_WORK_GRAPH_SMOKE
    "Build the validation-only deterministic RREA transport work-graph smoke"
    OFF
)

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


    if(RREA_WARPX_BUILD_TRANSPORT_WORK_GRAPH_SMOKE AND D STREQUAL "RZ")
        # The only test binaries that link the PRODUCTION lib_${SD} objects --
        # the header primitives here compile in the exact environment the
        # transport loops ship in.  The build sbatch executes both.
        foreach(pair IN ITEMS
            "rrea_transport_work_graph_smoke:RreaTransportWorkGraphSmoke.cpp"
            "rrea_charged_interleave_smoke:RreaChargedInterleaveSmoke.cpp")
            string(REPLACE ":" ";" pair_list "${pair}")
            list(GET pair_list 0 smoke_name)
            list(GET pair_list 1 smoke_source)
            add_executable(${smoke_name}_${SD} ${smoke_source})
            target_include_directories(${smoke_name}_${SD}
                PRIVATE
                    ${CMAKE_CURRENT_SOURCE_DIR}
                    ${RREA_AMREX_OVERLAY}/include
            )
            target_link_libraries(${smoke_name}_${SD}
                PRIVATE
                    lib_${SD}
                    rrea_amrex_field_solver
            )
            target_compile_features(${smoke_name}_${SD} PRIVATE cxx_std_17)
            target_compile_definitions(${smoke_name}_${SD} PRIVATE WARPX_RREA=1)
            # Distinct output name: the integrated WarpX build routes every
            # runtime target into one global bin/, where the native ctest copy
            # of the same smoke would otherwise silently overwrite this
            # production-linked twin (Unix Makefiles do not diagnose the
            # duplicate output).
            string(TOLOWER "${SD}" smoke_dim_suffix)
            set_target_properties(${smoke_name}_${SD}
                PROPERTIES
                    OUTPUT_NAME "${smoke_name}_${smoke_dim_suffix}"
                    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
            )
        endforeach()
    endif()
endforeach()
