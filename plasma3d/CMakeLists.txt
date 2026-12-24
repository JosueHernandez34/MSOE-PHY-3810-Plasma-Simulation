cmake_minimum_required(VERSION 3.16)
project(plasma3d LANGUAGES CXX)

# The reworked 3D model, self-contained in this folder. It only READS the frozen 0D/2D
# files one level up (src/config.hpp, src/fluid2d.hpp, tests/checkutil.hpp); the root
# CMakeLists.txt and every frozen file are untouched.
#   cmake -S plasma3d -B build3 -DPLASMA_STATIC_RUNTIME=ON
#   cmake --build build3
#   ctest --test-dir build3 --output-on-failure
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
option(PLASMA_STATIC_RUNTIME "Link the C++ runtime statically (fixes a DLL mix-up on some Windows setups)" OFF)

function(plasma_target name src)
  add_executable(${name} ${src})
  if(MSVC)
    target_compile_options(${name} PRIVATE /W4)
  else()
    target_compile_options(${name} PRIVATE -Wall -Wextra)
    if(PLASMA_STATIC_RUNTIME)
      target_link_options(${name} PRIVATE -static)
    endif()
  endif()
endfunction()

plasma_target(plasma3d src/main3d.cpp)

# The checks read config/ and fields2d.csv, so they run from the repository root.
get_filename_component(REPO_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
enable_testing()
foreach(chk check7_grid3d check8_poisson3d check9_transport3d check10_axisswap3d check11_reduce2d check12_mms3d check13_townsend check14_attachment)
  plasma_target(${chk} tests/${chk}.cpp)
  add_test(NAME ${chk} COMMAND ${chk} WORKING_DIRECTORY ${REPO_ROOT})
endforeach()
# Fails if any frozen 0D/2D file or baseline output differs from the v0.2.0 commit.
add_test(NAME guard_frozen_files COMMAND ${CMAKE_COMMAND} -DROOT=${REPO_ROOT} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/guard.cmake)
