# Copyright (c) 2017, Mate Soos
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
# THE SOFTWARE.

if(NOT WIN32)
    #add_cxx_flag_if_supported("-Wno-bitfield-constant-conversion")
    add_cxx_flag_if_supported("-Wduplicated-cond")
    add_cxx_flag_if_supported("-Wduplicated-branches")
    add_cxx_flag_if_supported("-Wlogical-op")
    add_cxx_flag_if_supported("-Wrestrict")
    add_cxx_flag_if_supported("-Wnull-dereference")
    add_cxx_flag_if_supported("-Wdouble-promotion")
    add_cxx_flag_if_supported("-Wshadow")
    add_cxx_flag_if_supported("-Wformat=2")
    add_cxx_flag_if_supported("-Wextra-semi")
    add_cxx_flag_if_supported("-pedantic")
    #add_cxx_flag_if_supported("-Wdeprecated")
endif()

configure_file("${CMAKE_CURRENT_SOURCE_DIR}/GitSHA1.cpp.in"
  "${CMAKE_CURRENT_BINARY_DIR}/GitSHA1.cpp" @ONLY)

set(BUDDY_SOURCES
    buddy-2.4/src/bddio.c
    buddy-2.4/src/bddop.c
    buddy-2.4/src/bvec.c
    buddy-2.4/src/cache.c
    buddy-2.4/src/fdd.c
    buddy-2.4/src/imatrix.c
    buddy-2.4/src/kernel.c
    buddy-2.4/src/pairs.c
    buddy-2.4/src/prime.c
    buddy-2.4/src/reorder.c
    buddy-2.4/src/tree.c
    buddy-2.4/src/cppext.cxx
)

set(SOURCES
    bce.cpp
    components/comp_analyzer.cpp
    components/comp_archetype.cpp
    components/comp_management.cpp
    compiler.cpp
    unicert_compiler.cpp
    counter.cpp
    proof/lrat_log.cpp
    proof/unicert.cpp
    outer_counter.cpp
    proof/sat_proof.cpp
    statistics.cpp
    clauseallocator.cpp
    components/MurmurHash3.cpp
    ${BUDDY_SOURCES}
    ganak.cpp
    ganak_c.cpp
    components/comp_cache_if.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/GitSHA1.cpp
)

add_library(ganak ${SOURCES})
if (BUDDY)
  target_compile_definitions(ganak PRIVATE BUDDY_ENABLED CACHESTATS)
endif()

# MurmurHash3.cpp intentionally falls through in its switch; silence the warning.
if (NOT MSVC)
  set_source_files_properties(components/MurmurHash3.cpp PROPERTIES COMPILE_OPTIONS "-Wno-implicit-fallthrough")
endif()

target_include_directories(ganak
  PRIVATE
    ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_BINARY_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/buddy-2.4/
    ${CMAKE_CURRENT_SOURCE_DIR}/buddy-2.4/src/
  PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(ganak
  PRIVATE
    approxmc
    treedecomp
    arjun
  PUBLIC
    Threads::Threads
    cryptominisat5
)
if(GANAK_UNICERT)
  target_compile_definitions(ganak PRIVATE GANAK_UNICERT)
  if(GANAK_UNICERT_WEIGHTED)
    target_compile_definitions(ganak PRIVATE GANAK_UNICERT_WEIGHTED)
    if(GANAK_UNICERT_SCALED)
      target_compile_definitions(ganak PRIVATE GANAK_UNICERT_SCALED)
    endif()
  endif()
endif()
if(KAHYPAR_FOUND)
  target_compile_definitions(ganak PRIVATE KAHYPAR_ENABLED)
  target_link_libraries(ganak PRIVATE kahypar)
endif()

set_target_properties(ganak PROPERTIES
  VERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
  SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
  RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
# On MinGW both DLL and EXE import libs share the libganak.dll.a name,
# so the ganak library and ganak-bin executable (OUTPUT_NAME=ganak)
# collide on the import lib. Rename the library's output on Windows to
# avoid the clash.
if(WIN32)
  set_target_properties(ganak PROPERTIES OUTPUT_NAME ganakwin)
endif()

# Keep one implementation of the direct methods for the CLI and the
# stand-alone exhaustive tests. They depend on GMP, not on solver state.
add_library(ganak-direct STATIC
    direct_count/composition/count.cpp
    direct_count/elimination/count.cpp
    direct_count/control/count.cpp
    direct_count/labels/count.cpp
    direct_count/relations/count.cpp
    direct_count/priced/count.cpp
    direct_count/coverage/count.cpp
    direct_count/circuit/affine.cpp
    direct_count/circuit/affine_proof.cpp
    direct_count/selector/blocks_proof.cpp
    direct_count/placement/placement_proof.cpp
    direct_count/circuit/circuit_proof.cpp
    direct_count/circuit/forward_proof.cpp
    direct_count/circuit/join_proof.cpp
    direct_count/circuit/gate_proof.cpp
    direct_count/count_proof/hide.cpp
    direct_count/count_proof/problem.cpp
    direct_count/elimination/proof.cpp
    direct_count/finite_domain/domains_proof.cpp
    direct_count/finite_domain/arrange.cpp
    direct_count/finite_domain/naming.cpp
    direct_count/finite_domain/pigeonholes.cpp
    direct_count/finite_domain/proof.cpp
    direct_count/relations/proof.cpp
    direct_count/circuit/and_tables.cpp
    direct_count/circuit/forward.cpp
    direct_count/circuit/image.cpp
    direct_count/circuit/inline.cpp
    direct_count/circuit/projected.cpp
    direct_count/circuit/quadratic.cpp
    direct_count/circuit/circuit.cpp
    direct_count/circuit/count.cpp
    direct_count/circuit/gates.cpp
    direct_count/circuit/simplify.cpp
    direct_count/finite_domain/count.cpp
    direct_count/finite_domain/lift.cpp
    direct_count/finite_domain/small_domains.cpp)
target_link_libraries(ganak-direct PUBLIC PkgConfig::GMP)
add_executable(ganak-bin main.cpp direct_count/root_count.cpp)
if(GANAK_UNICERT)
    target_compile_definitions(ganak-bin PRIVATE GANAK_UNICERT)
    if(GANAK_UNICERT_WEIGHTED)
      target_compile_definitions(ganak-bin PRIVATE GANAK_UNICERT_WEIGHTED)
      if(GANAK_UNICERT_SCALED)
        target_compile_definitions(ganak-bin PRIVATE GANAK_UNICERT_SCALED)
      endif()
    endif()
endif()
if(TARGET cadical)
    target_link_libraries(ganak-bin PRIVATE cadical)
    target_compile_definitions(ganak-bin PRIVATE GANAK_CONTROL_CADICAL)
endif()
add_executable(example-bin readme_examples/example.cpp)
add_executable(example-c-bin readme_examples/example.c)
add_executable(bdnnf-bin bdnnf/bdnnf_main.cpp bdnnf/bdnnf_verify.cpp bdnnf/bdnnf_query.cpp
  bdnnf/bdnnf_dump.cpp bdnnf/bdnnf_to_d4.cpp bdnnf/bdnnf_to_scpog.cpp bdnnf/bdnnf_dot.cpp bdnnf/bdnnf_compact.cpp bdnnf/bdnnf_stats.cpp)
target_link_libraries(bdnnf-bin PRIVATE PkgConfig::GMP)
# Only headers: the CNF parser and its rational weights
target_include_directories(bdnnf-bin PRIVATE
  $<TARGET_PROPERTY:cryptominisat5,INTERFACE_INCLUDE_DIRECTORIES>
  $<TARGET_PROPERTY:arjun,INTERFACE_INCLUDE_DIRECTORIES>)
add_executable(ganak-model-bin gmodel/gmodel_main.cpp gmodel/gmodel_parse.cpp gmodel/gmodel_encode.cpp)
add_executable(bdnnf-compact-fuzz fuzzers/bdnnf_compact_fuzz.cpp)
set_target_properties(bdnnf-compact-fuzz PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
add_executable(bdnnf-query-fuzz fuzzers/bdnnf_query_fuzz.cpp)
target_link_libraries(bdnnf-query-fuzz PRIVATE PkgConfig::GMP)
set_target_properties(bdnnf-query-fuzz PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
add_executable(buddy-fuzz fuzzers/buddy_fuzz.cpp ${BUDDY_SOURCES})
target_compile_definitions(buddy-fuzz PRIVATE CACHESTATS)
target_include_directories(buddy-fuzz PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/buddy-2.4/ ${CMAKE_CURRENT_SOURCE_DIR}/buddy-2.4/src/)
set_target_properties(buddy-fuzz PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
if(ZSTD_FOUND)
  # Plain library paths, not an imported target: keeps the exported static
  # ganak target usable without a matching find_dependency.
  foreach(t ganak ganak-bin bdnnf-bin bdnnf-compact-fuzz bdnnf-query-fuzz)
    target_include_directories(${t} PRIVATE ${ZSTD_INCLUDE_DIRS})
    target_link_libraries(${t} PRIVATE ${ZSTD_LIBRARY})
  endforeach()
endif()

target_link_libraries(ganak-bin
    PRIVATE
      ganak-direct
      ganak
      arjun
      PkgConfig::flint
      PkgConfig::MPFR
      PkgConfig::GMP
      approxmc
      treedecomp
)
target_link_libraries(ganak-model-bin
    PRIVATE
      ganak
      arjun
      PkgConfig::flint
      PkgConfig::MPFR
      PkgConfig::GMP
      approxmc
      treedecomp
)
target_include_directories(ganak-model-bin PRIVATE
    ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(example-bin
    PRIVATE
      ganak
      arjun
      PkgConfig::GMP
)
target_link_libraries(example-c-bin
    PRIVATE
      ganak
      arjun
      PkgConfig::GMP
)

target_include_directories(ganak-bin PRIVATE
    ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
)
target_include_directories(example-bin PRIVATE
    ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
)
target_include_directories(example-c-bin PRIVATE
    ${PROJECT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
)

if(ZLIB_FOUND)
    target_include_directories(ganak-bin PRIVATE ${ZLIB_INCLUDE_DIR})
    target_link_libraries(ganak-bin PUBLIC ${ZLIB_LIBRARY})
    target_include_directories(bdnnf-bin PRIVATE ${ZLIB_INCLUDE_DIR})
    target_link_libraries(bdnnf-bin PRIVATE ${ZLIB_LIBRARY})
endif()

if(CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
  set_target_properties(ganak-bin PROPERTIES
    OUTPUT_NAME ganak
    RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
    INSTALL_RPATH_USE_LINK_PATH TRUE
  )
  target_link_options(ganak-bin PRIVATE
    "SHELL:-s WASM=1"
    "SHELL:-s ALLOW_MEMORY_GROWTH=1"
    "SHELL:-s EXPORTED_RUNTIME_METHODS='[\"callMain\", \"ccall\", \"cwrap\", \"FS\", \"print\"]'"
    "SHELL:-s FORCE_FILESYSTEM=1"
  )
else()
  set_target_properties(ganak-bin PROPERTIES
    OUTPUT_NAME ganak
    RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
    INSTALL_RPATH_USE_LINK_PATH TRUE
  )
endif()

set_target_properties(example-bin PROPERTIES
  OUTPUT_NAME example
  RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
set_target_properties(example-c-bin PROPERTIES
  OUTPUT_NAME example_c
  RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
  INSTALL_RPATH_USE_LINK_PATH TRUE
  C_STANDARD 11
)
set_target_properties(ganak-model-bin PROPERTIES
  OUTPUT_NAME ganak-model
  RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
if(CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
  # the parser reports errors by throwing; wasm disables catching by default
  target_compile_options(ganak-model-bin PRIVATE -fexceptions)
  target_link_options(ganak-model-bin PRIVATE
    "-fexceptions"
    "SHELL:-s WASM=1"
    "SHELL:-s ALLOW_MEMORY_GROWTH=1"
    "SHELL:-s EXPORTED_RUNTIME_METHODS='[\"callMain\", \"ccall\", \"cwrap\", \"FS\", \"print\"]'"
    "SHELL:-s FORCE_FILESYSTEM=1"
  )
endif()
set_target_properties(bdnnf-bin PROPERTIES
  OUTPUT_NAME bdnnf
  RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
if(CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
  # bdnnf reports query errors by throwing; wasm disables catching by default
  target_compile_options(bdnnf-bin PRIVATE -fexceptions)
  target_link_options(bdnnf-bin PRIVATE
    "-fexceptions"
    "SHELL:-s WASM=1"
    "SHELL:-s ALLOW_MEMORY_GROWTH=1"
    "SHELL:-s EXPORTED_RUNTIME_METHODS='[\"callMain\", \"ccall\", \"cwrap\", \"FS\", \"print\"]'"
    "SHELL:-s FORCE_FILESYSTEM=1"
  )
endif()

ganak_add_public_header(ganak ${CMAKE_CURRENT_SOURCE_DIR}/ganak.hpp)
ganak_add_public_header(ganak ${CMAKE_CURRENT_SOURCE_DIR}/counter_config.hpp)
ganak_add_public_header(ganak ${CMAKE_CURRENT_SOURCE_DIR}/lit.hpp)
ganak_add_public_header(ganak ${CMAKE_CURRENT_SOURCE_DIR}/ganak_c.h)

# Ensure headers from sub-builds are copied before we compile against them.
foreach(_dep_copy_target
        CopyPublicHeaders_cryptominisat5
        CopyPublicHeaders_arjun
        CopyPublicHeaders_approxmc
        CopyPublicHeaders_treedecomp
        CopyPublicHeaders_sbva
        CopyPublicHeaders)
    if(TARGET ${_dep_copy_target})
        foreach(_tgt ganak ganak-bin bdnnf-bin example-bin example-c-bin)
            add_dependencies(${_tgt} ${_dep_copy_target})
        endforeach()
    endif()
endforeach()

# Public headers are fully known now; the CopyPublicHeaders target below reads
# this property, so it must be set before that target is created.
get_target_property(ganak_public_headers ganak PUBLIC_HEADER)

# -----------------------------------------------------------------------------
# Copy public headers into build directory include directory.
# The ganakConfig.cmake we generate in the build directory depends on
# this.
# -----------------------------------------------------------------------------
set(HEADER_DEST "${PROJECT_BINARY_DIR}/include/ganak")
add_custom_target(CopyPublicHeaders_ganak ALL)
foreach(public_header ${ganak_public_headers})
    get_filename_component(HEADER_NAME ${public_header} NAME)
    add_custom_command(TARGET CopyPublicHeaders_ganak PRE_BUILD
                       COMMAND ${CMAKE_COMMAND} -E make_directory
                               "${HEADER_DEST}"
                       COMMAND ${CMAKE_COMMAND} -E echo
                       "Copying ${HEADER_NAME} to ${HEADER_DEST}"
                       COMMAND ${CMAKE_COMMAND} -E
                           copy_if_different
                           ${public_header}
                           "${HEADER_DEST}"
                      )
endforeach()

foreach(_tgt ganak-bin example-bin example-c-bin)
    add_dependencies(${_tgt} CopyPublicHeaders_ganak)
endforeach()

install(TARGETS ganak
    EXPORT ${GANAK_EXPORT_NAME}
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/ganak"
)

install(TARGETS ganak-bin
    EXPORT ${GANAK_EXPORT_NAME}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(TARGETS bdnnf-bin
    EXPORT ${GANAK_EXPORT_NAME}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(TARGETS ganak-model-bin
    EXPORT ${GANAK_EXPORT_NAME}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

# ---------------------------------------------------------------
# Python extension module (pyganak)
# Activated by scikit-build-core via -DBUILD_PYTHON_EXTENSION=ON.
# Requires CMake >= 3.18 (python_add_library).
# (option defined early in root CMakeLists.txt so GMP/MPFR/flint discovery can use it)
# ---------------------------------------------------------------
if(BUILD_PYTHON_EXTENSION)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)

    python_add_library(pyganak MODULE WITH_SOABI
        ${PROJECT_SOURCE_DIR}/python/src/pyganak.cpp
    )

    target_compile_definitions(pyganak PRIVATE
        PYGANAK_VERSION="${PROJECT_VERSION}"
    )

    target_include_directories(pyganak PRIVATE
        ${PROJECT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}
    )

    target_link_libraries(pyganak PRIVATE
        ganak
        arjun
        PkgConfig::GMP
    )

    target_compile_features(pyganak PRIVATE cxx_std_20)

    install(TARGETS pyganak DESTINATION . COMPONENT python)
endif()
