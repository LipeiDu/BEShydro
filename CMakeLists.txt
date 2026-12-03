cmake_minimum_required(VERSION 3.16)
project(BEShydro LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(BESHYDRO_OPENMP "Build with OpenMP" ON)
option(BESHYDRO_NATIVE "Optimize for the host CPU (-march=native)" ON)

# --- dependencies -------------------------------------------------------------
find_package(GSL REQUIRED)

find_package(PkgConfig REQUIRED)
pkg_check_modules(LIBCONFIG REQUIRED IMPORTED_TARGET libconfig)

if(BESHYDRO_OPENMP)
  # Apple clang needs Homebrew's libomp; point CMake at it if present.
  if(APPLE AND NOT OpenMP_ROOT)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE _libomp OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_libomp)
      set(OpenMP_ROOT "${_libomp}")
    endif()
  endif()
  find_package(OpenMP)
endif()

# --- executable ---------------------------------------------------------------
# src/freezeout/*.cpp and external/cornelius-1.3/cornelius.cpp are #included into HydroPlugin.cpp,
# so only the top level of src/ is compiled.
file(GLOB BESHYDRO_SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)

add_executable(beshydro ${BESHYDRO_SOURCES})

target_include_directories(beshydro PRIVATE ${CMAKE_SOURCE_DIR}/include)

target_link_libraries(beshydro PRIVATE GSL::gsl PkgConfig::LIBCONFIG)

if(BESHYDRO_OPENMP AND OpenMP_CXX_FOUND)
  target_link_libraries(beshydro PRIVATE OpenMP::OpenMP_CXX)
endif()

if(BESHYDRO_NATIVE AND NOT CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64")
  target_compile_options(beshydro PRIVATE -march=native)
endif()

# Put the executable in the repository root, where run scripts expect it.
set_target_properties(beshydro PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR})
