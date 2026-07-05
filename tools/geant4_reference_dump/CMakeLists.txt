cmake_minimum_required(VERSION 3.16 FATAL_ERROR)
project(geant4_reference_dump LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Geant4 REQUIRED)
find_package(Threads REQUIRED)
include(${Geant4_USE_FILE})

add_executable(g4_reference_dump g4_reference_dump.cc)
target_link_libraries(g4_reference_dump PRIVATE ${Geant4_LIBRARIES} Threads::Threads)

if(EXISTS ${PROJECT_SOURCE_DIR}/g4_msc_slab.cc)
  add_executable(g4_msc_slab g4_msc_slab.cc)
  target_link_libraries(g4_msc_slab PRIVATE ${Geant4_LIBRARIES} Threads::Threads)
endif()

if(EXISTS ${PROJECT_SOURCE_DIR}/g4_photon_dump.cc)
  add_executable(g4_photon_dump g4_photon_dump.cc)
  target_link_libraries(g4_photon_dump PRIVATE ${Geant4_LIBRARIES} Threads::Threads)
endif()

if(EXISTS ${PROJECT_SOURCE_DIR}/g4_photon_finalstate.cc)
  add_executable(g4_photon_finalstate g4_photon_finalstate.cc)
  target_link_libraries(g4_photon_finalstate PRIVATE ${Geant4_LIBRARIES} Threads::Threads)
endif()

if(EXISTS ${PROJECT_SOURCE_DIR}/g4_brems_spectrum_dump.cc)
  add_executable(g4_brems_spectrum_dump g4_brems_spectrum_dump.cc)
  target_link_libraries(g4_brems_spectrum_dump PRIVATE ${Geant4_LIBRARIES} Threads::Threads)
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(g4_reference_dump PRIVATE -Wall -Wextra)
endif()
