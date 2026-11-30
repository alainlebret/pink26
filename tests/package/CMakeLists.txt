# Builds tests/package/consumer.c against an installed pink26 C library only
# (headers and static library under PINK26_PREFIX), as a user of the library would.
cmake_minimum_required(VERSION 3.18)
project(pink26_consumer LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

find_library(PINK26_LIBRARY NAMES pink26 PATHS "${PINK26_PREFIX}/lib" "${PINK26_PREFIX}/lib64"
             NO_DEFAULT_PATH REQUIRED)
add_executable(consumer consumer.c)
target_include_directories(consumer PRIVATE "${PINK26_PREFIX}/include")
target_link_libraries(consumer PRIVATE "${PINK26_LIBRARY}")
if(NOT WIN32)
  target_link_libraries(consumer PRIVATE m)
endif()
