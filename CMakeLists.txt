# Two builds share this file:
# - the Python extension pink26._core (nanobind + scikit-build-core; default);
# - with -DP26_PYTHON=OFF -DP26_C_LIBRARY=ON, the compiled C library alone
#   (static libpink26.a / pink26.lib, the public headers include/pink26/*.h and
#   LICENSE, installed by `cmake --install`), distributed by the workflow
#   .github/workflows/c-library.yml.
# The C-only development build (tests, sanitizers, fuzzing) uses the Makefile.
cmake_minimum_required(VERSION 3.18)

option(P26_PYTHON "Build the Python extension pink26._core" ON)
option(P26_C_LIBRARY "Build and install the static C library pink26" OFF)

# The version lives in pyproject.toml only.
file(STRINGS pyproject.toml P26_VERSION_LINE REGEX "^version = \"[0-9.]+\"" LIMIT_COUNT 1)
string(REGEX MATCH "[0-9.]+" P26_VERSION "${P26_VERSION_LINE}")
if(P26_PYTHON)
  project(pink26 VERSION ${P26_VERSION} LANGUAGES C CXX)
else()
  project(pink26 VERSION ${P26_VERSION} LANGUAGES C)
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 17)

# Library sources (never tests/). src/ops/ may be empty for now.
file(GLOB P26_SOURCES CONFIGURE_DEPENDS src/core/*.c src/legacy/*.c src/ops/*.c)

# Settings shared by every target built from P26_SOURCES.
function(p26_configure_target target)
  target_include_directories(${target} PRIVATE src/include src/legacy/include)
  target_compile_definitions(${target} PRIVATE MC_64_BITS UNIXIO PC)
  if(MSVC)
    # fopen/strerror raise C4996 under MSVC; the code is portable C11.
    target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
  endif()
  # libm: mcgeo.c calls sqrt, atan, sin, cos and fabs, ldist.c calls sqrt and
  # skeleton.c calls floor; the Microsoft runtime has them built in.
  if(NOT WIN32)
    target_link_libraries(${target} PRIVATE m)
  endif()
endfunction()

if(P26_PYTHON)
  find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module
               OPTIONAL_COMPONENTS Development.SABIModule)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_VARIABLE nanobind_ROOT OUTPUT_STRIP_TRAILING_WHITESPACE)
  find_package(nanobind CONFIG REQUIRED)

  nanobind_add_module(_core STABLE_ABI python/bindings/module.cpp python/bindings/topology.cpp python/bindings/skeleton.cpp python/bindings/parallel_skeleton.cpp python/bindings/grayscale.cpp python/bindings/watershed.cpp ${P26_SOURCES})
  target_include_directories(_core PRIVATE include)
  p26_configure_target(_core)
  install(TARGETS _core LIBRARY DESTINATION pink26)
endif()

if(P26_C_LIBRARY)
  add_library(pink26 STATIC ${P26_SOURCES})
  target_include_directories(pink26 PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                                           $<INSTALL_INTERFACE:include>)
  p26_configure_target(pink26)
  # Position-independent code, so that the library can also be linked into a
  # shared library or a Python extension.
  set_target_properties(pink26 PROPERTIES POSITION_INDEPENDENT_CODE ON)
  include(GNUInstallDirs)
  install(TARGETS pink26 ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
  install(DIRECTORY include/pink26 DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(FILES LICENSE README.md DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/pink26)
endif()

# -Werror is opt-in: a newer compiler must not break `pip install` from an sdist.
# CI turns it on (pip install -C cmake.define.P26_WERROR=ON).
option(P26_WERROR "Treat warnings in the C sources as errors" OFF)

# Strict warnings for the C sources only (the C++ binding includes nanobind).
if(MSVC)
  set(P26_C_WARNINGS /W4)
  if(P26_WERROR)
    list(APPEND P26_C_WARNINGS /WX)
  endif()
else()
  set(P26_C_WARNINGS -Wall -Wextra -Wpedantic -Wformat=2)
  if(P26_WERROR)
    list(APPEND P26_C_WARNINGS -Werror)
  endif()
endif()
set_source_files_properties(${P26_SOURCES} PROPERTIES COMPILE_OPTIONS "${P26_C_WARNINGS}")

# Warning policy for the admitted Pink files only (the files of src/legacy/ not
# listed in P26_OWNED_LEGACY_SOURCES). They keep Pink's int32_t locals for index_t
# (int64_t) values, which MSVC /W4 reports as narrowing conversions (C4244,
# C4267; clang -Wshorten-64-to-32 finds many of them in these files and none
# in pink26-owned code), Pink's signed constants (-1, INFINI) assigned to unsigned
# variables (C4245; the conversion is well defined in C), and Pink's unused
# parameters (C4100) and unreferenced static functions (C4505, the counterpart of
# -Wno-unused-function below). These five warnings are disabled for
# those files and no others: pink26-owned code keeps /W4 /WX in full.
# gcc and clang keep -Wall -Wextra on every file, except that the same files get
# -Wno-unused-parameter -Wno-unused-function: Pink guards frame accesses with
# assert(!is_on_frame(p, rs, N)), which NDEBUG (Release builds) removes, leaving
# N unused and is_on_frame() an unused static function.
# Files of src/legacy/ written by pink26. Same list as OWNED_LEGACY in the
# Makefile: edit both.
set(P26_OWNED_LEGACY_SOURCES xv.c legacy_guard.c topology.c mcimage_shim.c distance.c skeleton.c parallel_skeleton.c framing.c grayscale.c watershed.c point_selection.c)
file(GLOB P26_LEGACY_SOURCES CONFIGURE_DEPENDS src/legacy/*.c)
set(P26_ADMITTED_PINK_SOURCES ${P26_LEGACY_SOURCES})
foreach(owned IN LISTS P26_OWNED_LEGACY_SOURCES)
  list(REMOVE_ITEM P26_ADMITTED_PINK_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/legacy/${owned}")
endforeach()
if(MSVC)
  set_property(SOURCE ${P26_ADMITTED_PINK_SOURCES} APPEND PROPERTY COMPILE_OPTIONS
               /wd4244 /wd4267 /wd4245 /wd4100 /wd4505)
else()
  set_property(SOURCE ${P26_ADMITTED_PINK_SOURCES} APPEND PROPERTY COMPILE_OPTIONS
               -Wno-unused-parameter -Wno-unused-function)
endif()

