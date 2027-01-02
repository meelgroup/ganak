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

cmake_minimum_required(VERSION 3.20 FATAL_ERROR)

# CMP0104 (CUDA architectures default) was introduced in 3.18; guard needed
if(POLICY CMP0104)
    cmake_policy(SET CMP0104 NEW)
endif()

# -----------------------------------------------------------------------------
# Make RelWithDebInfo the default build type if otherwise not set
# -----------------------------------------------------------------------------
set(build_types Debug Release RelWithDebInfo MinSizeRel)
if(NOT CMAKE_BUILD_TYPE)
    message(STATUS "You can choose the type of build, options are:${build_types}")
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING
        "Options are ${build_types}"
        FORCE
    )

    # Provide drop down menu options in cmake-gui
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${build_types})
endif()
message(STATUS "Doing a ${CMAKE_BUILD_TYPE} build")

# -----------------------------------------------------------------------------
# Option to enable/disable assertions
# -----------------------------------------------------------------------------
# Filter out definition of NDEBUG from the default build configuration flags.
# We will add this ourselves if we want to disable assertions
foreach(build_config ${build_types})
    string(TOUPPER ${build_config} upper_case_build_config)
    foreach(language CXX C)
        set(VAR_TO_MODIFY "CMAKE_${language}_FLAGS_${upper_case_build_config}")
        string(REGEX REPLACE "(^| )[/-]D *NDEBUG($| )"
                             " "
                             replacement
                             "${${VAR_TO_MODIFY}}")
        set(${VAR_TO_MODIFY} "${replacement}" CACHE STRING "Default flags for ${build_config} configuration" FORCE)
    endforeach()
endforeach()

set(CMAKE_FIND_PACKAGE_NO_PACKAGE_REGISTRY ON)
set(CMAKE_EXPORT_PACKAGE_REGISTRY OFF)
project(ganak)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 99)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
include(GenerateExportHeader)
include(GNUInstallDirs)

message(STATUS "LIB directory is '${CMAKE_INSTALL_LIBDIR}'")
message(STATUS "BIN directory is '${CMAKE_INSTALL_BINDIR}'")

# contains some library search cmake scripts
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

# generate JSON file of compile commands -- useful for code extension
set(CMAKE_EXPORT_COMPILE_COMMANDS 1)

# Python extension — defined early so the GMP/MPFR/flint discovery below can use it.
option(BUILD_PYTHON_EXTENSION "Build the pyganak Python extension module" OFF)

# static compilation
option(BUILD_SHARED_LIBS "Build the shared library" ON)
option(X86_EXTENSIONS "Use POPCNT and SSE4.2 on x86 (not in the x86-64 baseline)" ON)
# STATIC_BINARY controls whether the ganak executable is linked fully statically.
# MSYS2 packages MPFR against the GMP DLL, even in libmpfr.a. Keep the
# MinGW import libraries unless a fully static toolchain is explicitly requested.
# Other platforms default to ON when BUILD_SHARED_LIBS=OFF, with an override
# (e.g. when building the Python wheel: BUILD_SHARED_LIBS=OFF embeds static .a
# deps in the .so, but we don't want a fully static ganak binary).
if(NOT BUILD_SHARED_LIBS AND NOT MINGW)
    option(STATIC_BINARY "Link the ganak binary fully statically" ON)
else()
    option(STATIC_BINARY "Link the ganak binary fully statically" OFF)
endif()

if((${CMAKE_SYSTEM_NAME} MATCHES "Linux") OR (${CMAKE_SYSTEM_NAME} MATCHES "Darwin"))
    if(STATIC_BINARY AND ${CMAKE_SYSTEM_NAME} MATCHES "Linux")
        message(STATUS "Linking ganak binary fully statically")
        set(CMAKE_EXE_LINKER_FLAGS
            "${CMAKE_EXE_LINKER_FLAGS} -static -static-libgcc -static-libstdc++")

        # CMake probes the compiler without -static, so its captured
        # CMAKE_<LANG>_IMPLICIT_LINK_LIBRARIES name the *shared* libgcc/libatomic
        # variants (gcc_s, gcc_s_asneeded, atomic_asneeded) whose .a counterparts
        # don't exist. Under -static -static-libgcc -static-libstdc++ the gcc/clang
        # driver links libgcc.a + libgcc_eh.a + libstdc++.a itself, so we don't
        # need CMake to re-inject anything. Clear both lists outright rather than
        # playing whack-a-mole with distro-specific names.
        set(CMAKE_C_IMPLICIT_LINK_LIBRARIES   "")
        set(CMAKE_CXX_IMPLICIT_LINK_LIBRARIES "")
    endif()
endif()

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

include(CheckCXXCompilerFlag)
include(CheckCCompilerFlag)
include(CheckLinkerFlag)
macro(add_cxx_flag_if_supported flagname)
  check_cxx_compiler_flag("${flagname}" HAVE_FLAG_${flagname})

  if(HAVE_FLAG_${flagname})
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${flagname}")
  endif()
endmacro()
macro(add_c_flag_if_supported flagname)
  check_c_compiler_flag("${flagname}" HAVE_FLAG_${flagname})

  if(HAVE_FLAG_${flagname})
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${flagname}")
  endif()
endmacro()
macro(add_link_flag_if_supported flagname)
  check_linker_flag(CXX "${flagname}" HAVE_FLAG_${flagname})

  if(HAVE_FLAG_${flagname})
    add_link_options("${flagname}")
  endif()
endmacro()

# Note: O3 gives slight speed increase, 1 more solved from SAT Comp'14 @ 3600s
if(NOT MSVC)
    add_compile_options(-g)

    add_compile_options("$<$<CONFIG:RelWithDebInfo>:-O3>")

    add_compile_options("$<$<CONFIG:Release>:-O3>")
    add_compile_options("$<$<CONFIG:Release>:-g0>")

    add_compile_options("$<$<CONFIG:Debug>:-O0>")

    foreach(flag_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_DEBUG)
        if(${flag_var} MATCHES "-O3")
            string(REGEX REPLACE "-O3" "-O0" ${flag_var} "${${flag_var}}")
        endif()
        if(${flag_var} MATCHES "-O2")
            string(REGEX REPLACE "-O2" "-O0" ${flag_var} "${${flag_var}}")
        endif()
    endforeach()

else()
    # see https://msdn.microsoft.com/en-us/library/fwkeyyhe.aspx for details
    # /ZI = include debug info
    # /Wall = all warnings

    add_compile_options("$<$<CONFIG:RelWithDebInfo>:/Ox>")
    add_compile_options("$<$<CONFIG:RelWithDebInfo>:/ZI>")

    add_compile_options("$<$<CONFIG:Release>:/Ox>")
    add_compile_options("$<$<CONFIG:Release>:/DNDEBUG>")
    add_compile_options("$<$<CONFIG:Release>:/ZI>")

    add_compile_options("$<$<CONFIG:Debug>:/Od>")

    # buffers security check
    add_compile_options(/GS)

    # Proper warning level
    add_compile_options(/W1)

    # Disable STL used in DLL-boundary warning
    add_compile_options(/wd4251)
    add_compile_options(/D_CRT_SECURE_NO_WARNINGS)

    # Wall is MSVC's Weverything, so annoying unless used from the start
    # and with judiciously used warning disables
    # add_compile_options(/Wall)

    # /Za = only ansi C98 & C++11
    # /Za is not recommended for use, not tested, etc.
    # see: http://stackoverflow.com/questions/5489326/za-compiler-directive-does-not-compile-system-headers-in-vs2010
    # add_compile_options(/Za)

    add_compile_options(/fp:precise)

    # exception handling. s = The exception-handling model that catches C++ exceptions only and tells the compiler to assume that functions declared as extern "C" may throw an exception.
    # exception handling. c = If used with s (/EHsc), catches C++ exceptions only and tells the compiler to assume that functions declared as extern "C" never throw a C++ exception.
    add_compile_options(/EHsc)

    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} /INCREMENTAL:NO")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} /PDBCOMPRESS")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} /STACK:1572864")

    set(DEF_INSTALL_CMAKE_DIR CMake)
endif()


option(ENABLE_ASSERTIONS "Build with assertions enabled" ON)
message(STATUS "build type is ${CMAKE_BUILD_TYPE}")
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set(ENABLE_ASSERTIONS OFF)
endif()

if(ENABLE_ASSERTIONS)
    # NDEBUG was already removed.
else()
    # Note this definition doesn't appear in the cache variables.
    add_compile_definitions(NDEBUG)
    add_cxx_flag_if_supported("-fno-stack-protector")
    add_compile_definitions(_FORTIFY_SOURCE=0)
endif()

# -----------------------------------------------------------------------------
# Flags
# -----------------------------------------------------------------------------
if(NOT WIN32)
    if(NOT ENABLE_TESTING AND ${CMAKE_SYSTEM_NAME} MATCHES "Linux")
        #add_cxx_flag_if_supported("-fvisibility=hidden")
    endif()

    # Everything is built -fPIC, the static binary too. Without this GCC must assume an
    # exported function can be interposed, so it does not inline it even within its own TU.
    add_cxx_flag_if_supported("-fno-semantic-interposition")
    if(X86_EXTENSIONS)
        add_cxx_flag_if_supported("-mpopcnt")
        add_cxx_flag_if_supported("-msse4.2")
    endif()
    if(CMAKE_BUILD_TYPE STREQUAL "Release")
      # add_cxx_flag_if_supported("-flto")
      # add_c_flag_if_supported("-flto")
      # add_link_flag_if_supported("-flto")
    else()
      add_cxx_flag_if_supported("-Wall")
      add_cxx_flag_if_supported("-Wextra")
      add_cxx_flag_if_supported("-Wunused")
      add_cxx_flag_if_supported("-Wsign-compare")
      add_cxx_flag_if_supported("-fno-omit-frame-pointer")
      add_cxx_flag_if_supported("-ggdb3")
      add_cxx_flag_if_supported("-g")
      add_cxx_flag_if_supported("-Wtype-limits")
      add_cxx_flag_if_supported("-Wuninitialized")
      add_cxx_flag_if_supported("-Wstrict-aliasing")
      add_cxx_flag_if_supported("-Wpointer-arith")
      add_cxx_flag_if_supported("-Wheader-guard")
      add_cxx_flag_if_supported("-Wformat-nonliteral")
      add_cxx_flag_if_supported("-Winit-self")
      add_cxx_flag_if_supported("-Wparentheses")
      add_cxx_flag_if_supported("-Wunreachable-code")
      add_cxx_flag_if_supported("-Wno-class-memaccess")
      add_cxx_flag_if_supported("-Wextra-semi-stmt")
      add_cxx_flag_if_supported("-Wnoweak-vtables")
      add_cxx_flag_if_supported("-Wdouble-promotion")
      add_cxx_flag_if_supported("-Warith-conversion")
    endif()
endif()

if(NOT WIN32)
    message(STATUS "${CMAKE_C_FLAGS}")
    add_c_flag_if_supported("-Wall")
    if(X86_EXTENSIONS)
        add_c_flag_if_supported("-msse4.2")
        add_c_flag_if_supported("-mpopcnt")
    endif()
endif()

option(SANITIZE "Use Clang sanitizers. You MUST use clang++ as the compiler for this to work" OFF)
if(SANITIZE)
    message(WARNING " --Using clang sanitizers -- you MUST use clang++ or the compile WILL fail")
    add_compile_options("-fsanitize=address")
    add_link_options("-fsanitize=address")
    add_link_options("-fsanitize=undefined")
    # add_compile_options("-fsanitize=integer")
    add_compile_options("-fsanitize=undefined")

    add_compile_options("-fsanitize=null")
    add_compile_options("-fsanitize=alignment")
    add_compile_options("-fno-sanitize-recover")

    add_compile_options("-fsanitize=return")
    add_compile_options("-fsanitize=bounds")
    # add_compile_options("-fsanitize=float-divide-by-zero")
    # add_compile_options("-fsanitize=integer-divide-by-zero")
    # add_compile_options("-fsanitize=unsigned-integer-overflow")
    # add_compile_options("-fsanitize=signed-integer-overflow")
    add_compile_options("-fsanitize=bool")
    add_compile_options("-fsanitize=enum")
    add_compile_options("-fsanitize=float-cast-overflow")
    add_compile_options("$<$<CONFIG:RelWithDebInfo>:-D_GLIBCXX_ASSERTIONS>")

    #add_compile_options("-Weverything")
    #add_compile_options("-Wshorten-64-to-32")
    #add_compile_options("-Wweak-vtables")
    #add_compile_options("-Wsign-conversion")
    #add_compile_options("-Wconversion")
endif()

option(ANALYZE "Run Clang static analyzer. You MUST use clang++ as the compiler for this to work" OFF)
if(ANALYZE)
    message(WARNING " --Using clang static analyzer -- you MUST use clang++ or the compile WILL fail")
    set(CMAKE_CXX_CLANG_TIDY "clang-tidy;-checks=clang-analyzer-*")
    set(CMAKE_C_CLANG_TIDY "clang-tidy;-checks=clang-analyzer-*")
endif()

# -----------------------------------------------------------------------------
# Dependencies
# -----------------------------------------------------------------------------
# When building statically, prefer .a over .so for all find_library/find_package calls
if(NOT BUILD_SHARED_LIBS AND (NOT MINGW OR STATIC_BINARY))
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a" ".so" ".dylib")
endif()
find_package(PkgConfig REQUIRED)
if(APPLE)
    execute_process(COMMAND brew --prefix OUTPUT_VARIABLE _homebrew_prefix OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_homebrew_prefix)
        set(ENV{PKG_CONFIG_PATH} "${_homebrew_prefix}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
    endif()
endif()
# Ensure /usr/local/lib/pkgconfig is searched (for locally-installed libraries).
if(EXISTS "/usr/local/lib/pkgconfig")
    set(ENV{PKG_CONFIG_PATH} "/usr/local/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()
# GMP, MPFR, and flint are external pre-built system libraries.  On Linux, a
# source-built static .a typically lacks -fPIC and cannot be linked into a shared
# object (.so).  Restore the platform-default suffix order (.so first) when building
# the Python extension on Linux so the shared versions are found instead.
# On macOS, Homebrew always builds static libs with PIC so the .a works fine, and
# using the .dylib would drag in a macOS-version-specific deployment target that
# breaks the wheel's declared minimum OS version.
if(BUILD_PYTHON_EXTENSION AND UNIX AND NOT APPLE)
    set(_saved_find_suffixes "${CMAKE_FIND_LIBRARY_SUFFIXES}")
    unset(CMAKE_FIND_LIBRARY_SUFFIXES)
endif()
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)
if(MINGW AND STATIC_BINARY)
    # MSYS2's gmp.h defaults to DLL imports. Apply gmp.pc's static flags
    # before adding subprojects so CryptoMiniSat also calls libgmp.a directly.
    add_compile_options(${GMP_STATIC_CFLAGS_OTHER})
endif()
find_library(GMPXX_LIBRARY NAMES gmpxx HINTS ${GMP_LIBRARY_DIRS})
if(GMPXX_LIBRARY)
    get_property(_gmp_iface_libs TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES)
    set_property(TARGET PkgConfig::GMP PROPERTY INTERFACE_LINK_LIBRARIES "${GMPXX_LIBRARY}" ${_gmp_iface_libs})
endif()
pkg_check_modules(MPFR REQUIRED IMPORTED_TARGET mpfr)
pkg_check_modules(flint REQUIRED IMPORTED_TARGET flint)
if(BUILD_PYTHON_EXTENSION AND UNIX AND NOT APPLE)
    set(CMAKE_FIND_LIBRARY_SUFFIXES "${_saved_find_suffixes}")
endif()

# MSYS2's gmp.h declares the DLL symbols unless told that we link libgmp.a
if(WIN32 AND NOT BUILD_SHARED_LIBS)
    add_compile_definitions(GMP_STATICLIB)
endif()

option(BUDDY "Build with BuDDy BDD counting of small components (--buddy)" OFF)

option(NOZLIB "Don't use zlib" OFF)
if(NOT NOZLIB AND NOT (NOT BUILD_SHARED_LIBS AND WIN32))
    find_package(ZLIB)
    if(ZLIB_FOUND)
        message(STATUS "OK, Found ZLIB!")
        add_compile_definitions(USE_ZLIB)
    else()
        message(STATUS "WARNING: Did not find ZLIB, gzipped file support will be disabled")
    endif()
endif()


include(FetchContent)

option(NOZSTD "Don't use zstd (BDNNF d-DNNF frames are then written uncompressed)" OFF)
set(ZSTD_FOUND OFF)
if(NOT NOZSTD)
    if(STATIC_BINARY)
        find_library(ZSTD_LIBRARY NAMES libzstd.a)
    else()
        find_library(ZSTD_LIBRARY NAMES zstd)
    endif()
    find_path(ZSTD_INCLUDE_DIRS zstd.h)
    if(ZSTD_LIBRARY AND ZSTD_INCLUDE_DIRS)
        set(ZSTD_FOUND ON)
        message(STATUS "OK, Found zstd: ${ZSTD_LIBRARY}")
    elseif(STATIC_BINARY)
        message(STATUS "No static libzstd.a found, fetching zstd")
        set(ZSTD_BUILD_PROGRAMS OFF CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_SHARED OFF CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_STATIC ON CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_TESTS OFF CACHE BOOL "" FORCE)
        set(ZSTD_LEGACY_SUPPORT OFF CACHE BOOL "" FORCE)
        FetchContent_Declare(zstd
            GIT_REPOSITORY https://github.com/facebook/zstd.git
            GIT_TAG        v1.5.7
            GIT_SHALLOW    TRUE
            SOURCE_SUBDIR  build/cmake)
        FetchContent_MakeAvailable(zstd)
        # BUILD_INTERFACE: keeps the fetched target out of ganak's export set.
        set(ZSTD_LIBRARY $<BUILD_INTERFACE:libzstd_static>)
        set(ZSTD_INCLUDE_DIRS ${zstd_SOURCE_DIR}/lib)
        set(ZSTD_FOUND ON)
    endif()
    if(ZSTD_FOUND)
        add_compile_definitions(USE_ZSTD)
    else()
        message(STATUS "WARNING: Did not find zstd, BDNNF files will be written uncompressed")
    endif()
endif()
# FetchContent_Populate with declared details is deprecated in CMake 3.30+ (CMP0169).
# We call it intentionally to clone-only without add_subdirectory, so silence the warning.
if(POLICY CMP0169)
    cmake_policy(SET CMP0169 OLD)
endif()


option(ENABLE_TESTING "Enables testing" ON)
# Shadow the cache variables, or our dependencies would build their own tests and
# Python modules too, and the pyganak wheel would install pyapproxmc and pycryptosat
set(ENABLE_TESTING OFF)
set(BUILD_PYTHON_EXTENSION OFF)

# Fixed versions, so building a release from source gets the code it was tested with: bump them
# when releasing. FetchContent keeps the first declaration of a name, so these also override the
# master branches that our dependencies fetch their own dependencies from.
macro(declare_pinned_deps)
    FetchContent_Declare(cryptominisat5
        GIT_REPOSITORY https://github.com/msoos/cryptominisat
        GIT_TAG        release/v5.20.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(arjun
        GIT_REPOSITORY https://github.com/meelgroup/arjun.git
        GIT_TAG        release/v2.13.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(approxmc
        GIT_REPOSITORY https://github.com/meelgroup/ApproxMC.git
        GIT_TAG        release/v4.4.5
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(treedecomp
        GIT_REPOSITORY https://github.com/meelgroup/treedecomp.git
        GIT_TAG        release/v1.0.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(cadical
        GIT_REPOSITORY https://github.com/meelgroup/cadical
        GIT_TAG        rel-3.0.1-meel.2
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(cadiback
        GIT_REPOSITORY https://github.com/meelgroup/cadiback
        GIT_TAG        rel-0.4.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(sbva
        GIT_REPOSITORY https://github.com/meelgroup/SBVA.git
        GIT_TAG        release/v1.3.0
        GIT_SHALLOW    TRUE)
    FetchContent_Declare(EvalMaxSAT
        GIT_REPOSITORY https://github.com/meelgroup/EvalMaxSAT.git
        GIT_TAG        9587d6e215054bfc74d0c496c01a12afd7a92a6e)
    FetchContent_Declare(kahypar
        GIT_REPOSITORY https://github.com/meelgroup/kahypar.git
        GIT_TAG        release/v1.4.0
        GIT_SHALLOW    TRUE
        GIT_SUBMODULES external_tools/WHFC external_tools/kahypar-shared-resources)
endmacro()

# ---- cadical / cadiback (transitive deps of arjun/cryptominisat) ----
# These are not used directly by ganak, but arjun's exported target lists
# them in its INTERFACE_LINK_LIBRARIES.  Import them here so CMake resolves
# them to actual library paths rather than bare -l flags.
set(cadical_DIR "" CACHE PATH "cadical build dir containing cadicalConfig.cmake")
if(cadical_DIR AND NOT TARGET cadical)
    find_package(cadical CONFIG REQUIRED HINTS "${cadical_DIR}")
    message(STATUS "cadical: using pre-built at ${cadical_DIR}")
endif()
set(cadiback_DIR "" CACHE PATH "cadiback build dir containing cadibackConfig.cmake")
if(cadiback_DIR AND NOT TARGET cadiback)
    find_package(cadiback CONFIG REQUIRED HINTS "${cadiback_DIR}")
    message(STATUS "cadiback: using pre-built at ${cadiback_DIR}")
endif()

# ---- CryptoMiniSat5 ----
set(cryptominisat5_DIR "" CACHE PATH "cryptominisat5 install/build prefix (contains lib/cmake/cryptominisat5/). Auto-resolved if empty.")
if(NOT TARGET cryptominisat5)
    if(cryptominisat5_DIR)
        find_package(cryptominisat5 CONFIG REQUIRED HINTS "${cryptominisat5_DIR}")
        message(STATUS "CryptoMiniSat5: using pre-built at ${cryptominisat5_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../cryptominisat/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../cryptominisat"
                         "${CMAKE_CURRENT_BINARY_DIR}/cryptominisat-build")
        message(STATUS "CryptoMiniSat5: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(cryptominisat5)
        message(STATUS "CryptoMiniSat5: fetched from GitHub")
    endif()
endif()

# ---- Arjun ----
set(arjun_DIR "" CACHE PATH "arjun install/build prefix (contains lib/cmake/arjun/). Auto-resolved if empty.")
if(NOT TARGET arjun)
    if(arjun_DIR)
        find_package(arjun CONFIG REQUIRED HINTS "${arjun_DIR}")
        message(STATUS "Arjun: using pre-built at ${arjun_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../arjun/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../arjun"
                         "${CMAKE_CURRENT_BINARY_DIR}/arjun-build")
        message(STATUS "Arjun: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(arjun)
        message(STATUS "Arjun: fetched from GitHub")
    endif()
endif()

# ---- ApproxMC ----
set(approxmc_DIR "" CACHE PATH "approxmc install/build prefix (contains lib/cmake/approxmc/). Auto-resolved if empty.")
if(NOT TARGET approxmc)
    if(approxmc_DIR)
        find_package(approxmc CONFIG REQUIRED HINTS "${approxmc_DIR}")
        message(STATUS "ApproxMC: using pre-built at ${approxmc_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../approxmc/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../approxmc"
                         "${CMAKE_CURRENT_BINARY_DIR}/approxmc-build")
        message(STATUS "ApproxMC: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(approxmc)
        message(STATUS "ApproxMC: fetched from GitHub")
    endif()
endif()

# ---- TreeDecomp ----
# Used directly by ganak (counter.hpp / outer_counter.cpp include
# <treedecomp/TreeDecomposition.hpp>), so its imported target must be
# available to propagate INTERFACE_INCLUDE_DIRECTORIES.
set(treedecomp_DIR "" CACHE PATH "treedecomp install/build prefix (contains treedecompConfig.cmake). Auto-resolved if empty.")
if(NOT TARGET treedecomp)
    if(treedecomp_DIR)
        find_package(treedecomp CONFIG REQUIRED HINTS "${treedecomp_DIR}")
        message(STATUS "TreeDecomp: using pre-built at ${treedecomp_DIR}")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../treedecomp/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../treedecomp"
                         "${CMAKE_CURRENT_BINARY_DIR}/treedecomp-build")
        message(STATUS "TreeDecomp: using sibling repo")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(treedecomp)
        message(STATUS "TreeDecomp: fetched from GitHub")
    endif()
endif()

unset(ENABLE_TESTING)
unset(BUILD_PYTHON_EXTENSION)

# ---- KaHyPar ----
# GPLv3: binaries that contain it have to be distributed under the GPLv3
option(NOKAHYPAR "Don't use KaHyPar (hyper-cut, --hc, is then off)" ${EMSCRIPTEN})
set(kahypar_DIR "" CACHE PATH "KaHyPar install/build prefix (contains kahyparConfig.cmake). Auto-resolved if empty.")
set(KAHYPAR_DIR "${PROJECT_SOURCE_DIR}/../../kahypar" CACHE PATH "KaHyPar source dir, used if it exists")
set(KAHYPAR_FOUND OFF)
if(NOT NOKAHYPAR)
    if(TARGET kahypar)
        message(STATUS "KaHyPar: using the target of the parent project")
    elseif(kahypar_DIR)
        find_package(kahypar CONFIG REQUIRED HINTS "${kahypar_DIR}")
        message(STATUS "KaHyPar: using pre-built at ${kahypar_DIR}")
    elseif(EXISTS "${KAHYPAR_DIR}/lib/standalone/CMakeLists.txt")
        add_subdirectory("${KAHYPAR_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/kahypar-build")
        message(STATUS "KaHyPar: using ${KAHYPAR_DIR}")
    else()
        declare_pinned_deps()
        FetchContent_MakeAvailable(kahypar)
        message(STATUS "KaHyPar: fetched from GitHub")
    endif()
    set(KAHYPAR_FOUND ON)
endif()

set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)

# Collect all compile definitions set so far into a string for embedding
# via @COMPILE_DEFINES@ in GitSHA1.cpp.in
get_directory_property(DirDefs COMPILE_DEFINITIONS)
set(COMPILE_DEFINES "")
foreach(d ${DirDefs})
    set(COMPILE_DEFINES "${COMPILE_DEFINES} -D${d}")
endforeach()
message(STATUS "All defines at startup: ${COMPILE_DEFINES}")

macro(ganak_add_public_header LIBTARGET HEADER)
    get_target_property(EXISTING_PUBLIC_HEADERS ${LIBTARGET} PUBLIC_HEADER)
    if(EXISTING_PUBLIC_HEADERS)
        list(APPEND EXISTING_PUBLIC_HEADERS "${HEADER}")
    else()
        # Do not append to empty list
        set(EXISTING_PUBLIC_HEADERS "${HEADER}")
    endif()
    set_target_properties(
        ${LIBTARGET}
        PROPERTIES
        PUBLIC_HEADER "${EXISTING_PUBLIC_HEADERS}"
     )
endmacro()


set(DEF_INSTALL_CMAKE_DIR lib/cmake/ganak)
set(GANAK_INSTALL_CMAKE_DIR ${DEF_INSTALL_CMAKE_DIR} CACHE PATH
    "Installation directory for ganak CMake files")

# -----------------------------------------------------------------------------
# Add GIT version
# -----------------------------------------------------------------------------
function(SetVersionNumber PREFIX VERSION_MAJOR VERSION_MINOR VERSION_PATCH)
  set(${PREFIX}_VERSION_MAJOR ${VERSION_MAJOR} PARENT_SCOPE)
  set(${PREFIX}_VERSION_MINOR ${VERSION_MINOR} PARENT_SCOPE)
  set(${PREFIX}_VERSION_PATCH ${VERSION_PATCH} PARENT_SCOPE)
  set(${PREFIX}_VERSION
        "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}"
        PARENT_SCOPE)
endfunction()

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/GetGitSHA1.cmake")
get_git_sha1(GIT_SHA1)
message(STATUS "GIT hash found: ${GIT_SHA1}")
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml" PYPROJECT_TOML_CONTENTS)
string(REGEX MATCH "version = \"([0-9]+\\.[0-9]+\\.[0-9]+)\"" _ ${PYPROJECT_TOML_CONTENTS})
set(GANAK_FULL_VERSION "${CMAKE_MATCH_1}")
message(STATUS "Version read from pyproject.toml: ${GANAK_FULL_VERSION}")

string(REPLACE "." ";" GANAK_FULL_VERSION_LIST ${GANAK_FULL_VERSION})
SetVersionNumber("PROJECT" ${GANAK_FULL_VERSION_LIST})
message(STATUS "PROJECT_VERSION: ${PROJECT_VERSION}")
message(STATUS "PROJECT_VERSION_MAJOR: ${PROJECT_VERSION_MAJOR}")
message(STATUS "PROJECT_VERSION_MINOR: ${PROJECT_VERSION_MINOR}")
message(STATUS "PROJECT_VERSION_PATCH: ${PROJECT_VERSION_PATCH}")


# -----------------------------------------------------------------------------
# Provide an export name to be used by targets that wish to export themselves.
# -----------------------------------------------------------------------------
set(GANAK_EXPORT_NAME "ganakTargets")

option(GANAK_ENABLE_AVX2 "Enable runtime-dispatched AVX2 finite-domain propagation" ON)
if(NOT GANAK_ENABLE_AVX2)
  add_compile_definitions(GANAK_DISABLE_AVX2)
endif()
add_subdirectory(src)

# Count-2 checker kernels are intentionally standalone: no links to Ganak,
# SAT libraries, structural counters, or recognizers.
if(NOT CMAKE_CROSSCOMPILING AND NOT MSVC)
  add_executable(certify197_domains scripts/certify197_domains.cpp)
  add_executable(certify197_ternary scripts/certify197_ternary.cpp)
  add_executable(certify197_transfer scripts/certify197_transfer.cpp)
  add_executable(certify197_choices_kernel scripts/certify197_choices_kernel.cpp)
  foreach(checker certify197_domains certify197_ternary certify197_transfer certify197_choices_kernel)
    set_target_properties(${checker} PROPERTIES CXX_STANDARD 17 RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
    target_link_libraries(${checker} PRIVATE PkgConfig::GMP)
  endforeach()
endif()

# -----------------------------------------------------------------------------
# Add uninstall target for makefiles
# -----------------------------------------------------------------------------
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
    IMMEDIATE @ONLY
)

add_custom_target(uninstall_ganak
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake
)

if(ENABLE_TESTING)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  message(STATUS "Python 3 -- Python3_EXECUTABLE=${Python3_EXECUTABLE}")
  message(STATUS "Python 3 -- Python3_VERSION=${Python3_VERSION}")
  enable_testing()
  if(TARGET certify197_domains)
    add_test(NAME certify197_domains_fuzz COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_certify197_domains.py
      --backend $<TARGET_FILE:certify197_domains> --num 300)
    add_test(NAME certify197_ternary_fuzz COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_certify197_ternary.py
      --backend $<TARGET_FILE:certify197_ternary> --num 20)
    add_test(NAME certify197_projection_fuzz COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_certify197_projection.py)
    add_test(NAME certify197_count2_fuzz COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/certify197.py
      --backend $<TARGET_FILE:certify197_domains>
      --ternary-backend $<TARGET_FILE:certify197_ternary>
      --transfer-backend $<TARGET_FILE:certify197_transfer>
      --choices-kernel $<TARGET_FILE:certify197_choices_kernel>
      --ganak $<TARGET_FILE:ganak-bin> --num 150)
  endif()
  add_subdirectory(tests/cnf-files)
  add_test(NAME guarded_fuzz COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_guarded.py $<TARGET_FILE:ganak-bin> --cases 8)
  add_test(NAME schedule_projected_fuzz COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_schedule.py $<TARGET_FILE:ganak-bin> --cases 8)
  # One full cycle covers both widths, 4-6 instructions and each near miss.
  add_test(NAME schedule_ordinary_fuzz COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_schedule.py $<TARGET_FILE:ganak-bin> --ordinary --cases 24)
  add_test(NAME buddy-fuzz COMMAND buddy-fuzz --num 500 --seed 1)
  add_executable(frontier-count-test tests/frontier_counts.cpp)
  target_include_directories(frontier-count-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(frontier-count-test PRIVATE PkgConfig::GMP)
  add_test(NAME frontier_counts COMMAND frontier-count-test)
  add_executable(selector-count-test tests/selector_counts.cpp)
  target_include_directories(selector-count-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(selector-count-test PRIVATE PkgConfig::GMP)
  add_test(NAME selector_counts COMMAND selector-count-test)
  add_executable(fields-test tests/fields.cpp)
  target_include_directories(fields-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  target_link_libraries(fields-test PRIVATE arjun PkgConfig::flint PkgConfig::MPFR PkgConfig::GMP)
  add_test(NAME fields COMMAND fields-test)
  function(add_direct_test target test)
    add_executable(${target} tests/${test}.cpp)
    target_include_directories(${target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_link_libraries(${target} PRIVATE ganak-direct)
    add_test(NAME ${test} COMMAND ${target})
  endfunction()
  add_direct_test(or-normalize-test or_normalize)
  add_direct_test(project-factor-test project_factor)
  add_test(NAME clause_view_cli COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_clause_view.py $<TARGET_FILE:ganak-bin> --size 52)
  add_direct_test(coverage-test coverage_counts)
  add_direct_test(polarity-orientation-test polarity_orientation)
  add_direct_test(finite-domain-test finite_domain_counts)
  add_direct_test(circuit-count-test circuit_counts)
  add_direct_test(parity-projection-test parity_projection)
  add_direct_test(projected-count-test projected_counts)
  add_direct_test(and-tables-test and_tables)
  add_direct_test(composition-test composition)
  add_direct_test(elimination-test elimination)
  add_direct_test(control-priority-test control_priority)
  add_direct_test(control-counts-test control_counts)
  add_direct_test(choice-splits-test choice_splits)
  add_direct_test(shared-guard-test shared_guard)
  add_direct_test(diagram-test diagram)
  add_direct_test(bdd-growth-test bdd_growth)
  add_direct_test(word-order-test word_order)
  add_direct_test(project-order-test project_order)
  add_direct_test(queued-projection-test fuzz_queued_projection)
  add_direct_test(tight-avx2-test tight_avx2)
  add_executable(verify_queued_projection tests/verify_queued_projection.cpp)
  target_include_directories(verify_queued_projection PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  target_link_libraries(verify_queued_projection PRIVATE ganak-direct)
  add_test(NAME large_projection COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_large_projection.py $<TARGET_FILE:ganak-bin>
    --generate --verifier $<TARGET_FILE:verify_queued_projection>)
  add_test(NAME projected_csp_fallback COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_projected_csp_fallback.py $<TARGET_FILE:ganak-bin>)
  add_direct_test(projection-fuzz-test fuzz_projection)
  add_direct_test(projected-forcing-fuzz-test fuzz_projected_forcing)
  add_test(NAME fuzz_projected_csp COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_projected_csp.py $<TARGET_FILE:ganak-bin> 20)
  add_test(NAME projected_box_oracle COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_projected_box.py --self-test)
  add_test(NAME projected_resolution_oracle COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_projection_resolution.py --self-test)
  add_test(NAME projection_controls COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_projection_controls.py --ganak $<TARGET_FILE:ganak-bin>)
  foreach(method color_projection flat_ternary tight_domains exclusions projected_selectors wide_matching)
    add_test(NAME fuzz_${method} COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_${method}.py --ganak $<TARGET_FILE:ganak-bin> --num 20)
  endforeach()
  target_include_directories(projected-forcing-fuzz-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/direct_count)
  target_link_libraries(project-order-test PRIVATE cryptominisat5)
  # The headers are copied into the build tree by a separate target.
  if(TARGET CopyPublicHeaders_cryptominisat5)
    add_dependencies(project-order-test CopyPublicHeaders_cryptominisat5)
  endif()
  if(TARGET cadical)
    add_direct_test(project-greedy-test project_greedy)
    target_link_libraries(project-greedy-test PRIVATE cadical)
    add_direct_test(projected-completion-test projected_completion)
    target_link_libraries(projected-completion-test PRIVATE cadical)
    add_direct_test(control-backbone-test control_backbone)
    target_link_libraries(control-backbone-test PRIVATE cadical)
    add_direct_test(control-prefix-test control_prefix)
    target_link_libraries(control-prefix-test PRIVATE cadical)
    add_direct_test(control-patterns-test control_patterns)
    target_link_libraries(control-patterns-test PRIVATE cadical)
    add_direct_test(project-cover-test project_cover)
    target_link_libraries(project-cover-test PRIVATE cadical)
    add_direct_test(order-witness-test order_witness)
    target_link_libraries(order-witness-test PRIVATE cadical)
  endif()
  add_direct_test(labels-test labels)
  add_direct_test(arc-conflicts-test arc_conflicts)
  add_direct_test(arc-process-test arc_process)
  add_direct_test(arc-prices-test arc_prices)
  add_direct_test(spool-test spool)
  add_direct_test(route-cert-test route_cert)
  target_link_libraries(route-cert-test PRIVATE ganak)
  add_direct_test(lrat-log-test lrat_log)
  target_link_libraries(lrat-log-test PRIVATE ganak)
  if(ZSTD_FOUND)
    target_include_directories(lrat-log-test PRIVATE ${ZSTD_INCLUDE_DIRS})
    target_link_libraries(lrat-log-test PRIVATE ${ZSTD_LIBRARY})
  endif()
  add_direct_test(comp-cache-test comp_cache)
  target_link_libraries(comp-cache-test PRIVATE ganak arjun)
  add_direct_test(comp-pack-test comp_pack)
  target_link_libraries(comp-pack-test PRIVATE ganak arjun)
  add_direct_test(comp-analyzer-test comp_analyzer)
  target_link_libraries(comp-analyzer-test PRIVATE ganak arjun approxmc treedecomp)
  # They change the layout of Counter
  target_compile_definitions(comp-analyzer-test PRIVATE $<TARGET_PROPERTY:ganak,COMPILE_DEFINITIONS>)
  target_include_directories(comp-analyzer-test PRIVATE $<TARGET_PROPERTY:ganak,INCLUDE_DIRECTORIES>)
  add_direct_test(relations-test relations)
  add_direct_test(affine-recovery-test affine_recovery)
  add_direct_test(affine-proof-test affine_proof)
  add_direct_test(gate-proof-test gate_proof)
  add_direct_test(elim-proof-test elim_proof)
  add_direct_test(obligations-test obligations)
  add_direct_test(projected-extensions-test projected_extensions)
  add_direct_test(projected-witness-test projected_witness)
  add_direct_test(projection-sweep-test projection_sweep)
  add_direct_test(priced-test priced)
  add_direct_test(gauss-field-test gauss_field)
  target_link_libraries(gauss-field-test PRIVATE arjun)
  add_dependencies(gauss-field-test ganak) # ganak waits for the copied Arjun headers
  add_direct_test(transversal-fuzz-test transversal_fuzz)
  add_direct_test(upsets-fuzz-test upsets_fuzz)
  add_direct_test(tensor-test tensor)
  add_direct_test(cover-diagram-fuzz-test cover_diagram_fuzz)
  add_direct_test(weighted-order-fuzz-test weighted_order_fuzz)
  add_direct_test(path-order-fuzz-test path_order_fuzz)
  add_test(NAME independent_elimination COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_verify_elimination.py)
  add_test(NAME priced_cli COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_priced.py $<TARGET_FILE:ganak-bin>)
  add_test(NAME weight_scale_cli COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_weight_scale.py $<TARGET_FILE:ganak-bin>)
  add_executable(polarity-bound-test tests/polarity_bound.cpp)
  target_include_directories(polarity-bound-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  target_link_libraries(polarity-bound-test PRIVATE PkgConfig::GMP)
  add_test(NAME polarity_bound COMMAND polarity-bound-test)
  # Polarity private ranges, weighted joins and polynomial joins against
  # brute force, fixed seeds. The full runs use larger --num and --stress.
  add_test(NAME polarity_private COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_polarity_private.py --ganak $<TARGET_FILE:ganak-bin> --num 60)
  add_test(NAME polarity_cardinality COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/fuzz_polarity_cardinality.py --ganak $<TARGET_FILE:ganak-bin> --num 40 --stress)
  set_tests_properties(polarity_private polarity_cardinality PROPERTIES TIMEOUT 300)
  # Without Lean, certify_lean is reported as skipped
  if(TARGET cadical AND NOT WIN32)
    set(CERTIFY_LEAN ${CMAKE_CURRENT_SOURCE_DIR}/lean/.lake/build/bin/certify)
    # certify_scpog too, without a checkout of https://github.com/rebryant/scpog
    set(SCPOG_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../scpog CACHE PATH "Checkout of SCPOG, for its checker")
    set(SCPOG_SRC ${SCPOG_DIR}/cpog/checker)
    if(EXISTS ${SCPOG_SRC}/cpog-check.c)
      enable_language(C)
      add_executable(scpog-check ${SCPOG_SRC}/cpog-check.c ${SCPOG_SRC}/q25.c)
      target_compile_options(scpog-check PRIVATE -w)
      set_target_properties(scpog-check PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
    endif()
    # certify_unicert is skipped, without a checkout of https://github.com/chris-ai1/model-counting-proof-language, built with: lake build check-arjun check-tables check-ganak
    set(PROOF_LANGUAGE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../model-counting-proof-language CACHE PATH "Checkout of the proof language, for its checker")
    foreach(mode tools lean arjun weights count scpog unicert)
      add_test(NAME certify_${mode} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/certify.py ${mode}
        $<TARGET_FILE:ganak-bin> $<TARGET_FILE:bdnnf-bin> ${CERTIFY_LEAN}
        ${PROJECT_BINARY_DIR}/scpog-check ${PROOF_LANGUAGE_DIR}/.lake/build/bin/check-arjun)
      set_tests_properties(certify_${mode} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 60)
    endforeach()
    # It also runs each CNF again with --unicertstrict 1, and with proofs by tables
    set_tests_properties(certify_unicert PROPERTIES TIMEOUT 600)
    # Random CNFs of small width: the counts with and without --unicert, and the checker on each certificate
    add_test(NAME unicert_tables COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/unicert_tables.py
      $<TARGET_FILE:ganak-bin> ${PROOF_LANGUAGE_DIR}/.lake/build/bin 120 1)
    set_tests_properties(unicert_tables PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 600)
    # CNFs for the polarity counter, also random ones: the checker on each certificate by decision diagrams
    add_test(NAME unicert_diagrams COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/unicert_diagrams.py
      $<TARGET_FILE:ganak-bin> ${PROOF_LANGUAGE_DIR}/.lake/build/bin 60 1)
    set_tests_properties(unicert_diagrams PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900)
    # The same CNFs with --unicerthorn 1: the libraries horn and layers, proven by 'check-layers' (falls back to 'check')
    add_test(NAME unicert_layers COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/unicert_layers.py
      $<TARGET_FILE:ganak-bin> ${PROOF_LANGUAGE_DIR}/.lake/build/bin 120 1)
    set_tests_properties(unicert_layers PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900)
  endif()

  if(BUILD_PYTHON_EXTENSION)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
    add_test(NAME python
      COMMAND ${Python_EXECUTABLE} -m pytest -p no:cacheprovider ${PROJECT_SOURCE_DIR}/python/tests)
    set_tests_properties(python PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:pyganak>")
    add_test(NAME python_vs_cli
      COMMAND ${Python_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/tests/fuzz_vs_cli.py
        --ganak $<TARGET_FILE:ganak-bin>
        --module $<TARGET_FILE_DIR:pyganak>
        --out ${PROJECT_BINARY_DIR}/fuzz-python
        --seed 1 -n 500)
    set_tests_properties(python_vs_cli PROPERTIES RUN_SERIAL ON)
  endif()
endif()

# -----------------------------------------------------------------------------
# Export our targets so that other CMake based projects can interface with
# the build of ganak in the build-tree
# -----------------------------------------------------------------------------
set(GANAK_TARGETS_FILENAME "ganakTargets.cmake")
set(GANAK_CONFIG_FILENAME "ganakConfig.cmake")

# Export targets
set(MY_TARGETS ganak)
export(
    TARGETS ${MY_TARGETS}
    FILE "${CMAKE_CURRENT_BINARY_DIR}/${GANAK_TARGETS_FILENAME}"
)

# Build-tree config (absolute paths, for use without installation)
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ganakConfig-buildtree.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/${GANAK_CONFIG_FILENAME}"
    @ONLY
)

# Export this package to the CMake user package registry
# Now the user can just use find_package(ganak) on their system
export(PACKAGE ganak)

# Install-tree config and version files (relocatable via CMakePackageConfigHelpers)
set(GANAK_INSTALL_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
set(GANAK_VERSION_FILENAME "ganakConfigVersion.cmake")

include(CMakePackageConfigHelpers)
configure_package_config_file(ganakConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}/${GANAK_CONFIG_FILENAME}"
    INSTALL_DESTINATION "${GANAK_INSTALL_CMAKE_DIR}"
    PATH_VARS GANAK_INSTALL_INCLUDEDIR
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/${GANAK_VERSION_FILENAME}"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}/${GANAK_CONFIG_FILENAME}"
    "${CMAKE_CURRENT_BINARY_DIR}/${GANAK_VERSION_FILENAME}"
    DESTINATION "${GANAK_INSTALL_CMAKE_DIR}"
)

# Install the export set for use with the install-tree
install(
    EXPORT ${GANAK_EXPORT_NAME}
    DESTINATION "${GANAK_INSTALL_CMAKE_DIR}"
)
