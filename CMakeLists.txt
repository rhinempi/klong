cmake_minimum_required(VERSION 3.5...4.1)
project(klong)
set(CMAKE_VERBOSE_MAKEFILE ON)

if (CMAKE_VERSION VERSION_LESS "3.1")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11")
else ()
    set(CMAKE_CXX_STANDARD 11)
endif ()

option(COVERAGE "Generate coverage report" OFF)
option(STATIC_BUILD "Build static executation" OFF)
option(SANITIZER "Enable sanitizers" OFF)
option(TSAN "Enable thread sanitizers" OFF)
option(BUNDLED_GGCAT "Build the default GGCAT counting helper" ON)
option(BUNDLED_PIGZ "Build and embed optional parallel gzip compressor" ON)
option(BUNDLED_SAMTOOLS "Build and link SAMtools into klong" ON)

include_directories(src)
FILE(GLOB_RECURSE ASMBL_SOURCE "src/assembly/*.cpp")
set(LCASM_SOURCE
    src/localasm/end_walk.cpp
    src/localasm/hash_mapper.cpp
    src/localasm/local_assemble.cpp)
FILE(GLOB_RECURSE IDBA_SOURCE "src/idba/*.cpp")
FILE(GLOB_RECURSE SDBG_SOURCE "src/sdbg/*.cpp")
FILE(GLOB_RECURSE CX1_SOURCE "src/sorting/*.cpp")
FILE(GLOB_RECURSE SEQ_SOURCE "src/sequence/*.cpp")
FILE(GLOB_RECURSE TOOLKIT_SOURCE "src/tools/*.cpp")
FILE(GLOB_RECURSE BLOOM_FILTER_SOURCE "bloom_filter/*.cpp")

LIST(APPEND OTHER_SOURCE
        src/main.cpp
        src/main_assemble.cpp
        src/main_buildlib.cpp
        src/main_iterate.cpp
        src/main_local_assemble.cpp
        src/main_sdbg_build.cpp
        src/iterate/contig_end_consensus.cpp
        src/iterate/contig_end_mapper.cpp
        src/utils/options_description.cpp
        )

if (STATIC_BUILD)
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
endif (STATIC_BUILD)

find_package(ZLIB REQUIRED)
find_package(BZip2 REQUIRED)
find_package(OpenMP REQUIRED)
find_package(Threads REQUIRED)

# Keep the upstream C implementation separate from Klong's C++ sources.
add_library(flash STATIC
        src/flash/flash.c
        src/flash/combine_reads.c
        src/flash/iostream.c
        src/flash/read_io.c
        src/flash/read_queue.c
        src/flash/read_util.c
        src/flash/util.c)
set_target_properties(flash PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_compile_definitions(flash PRIVATE _GNU_SOURCE _FILE_OFFSET_BITS=64)
target_include_directories(flash PRIVATE ${ZLIB_INCLUDE_DIRS})
set_source_files_properties(src/flash/flash.c PROPERTIES
        COMPILE_DEFINITIONS "main=main_flash")
target_link_libraries(flash PUBLIC ${ZLIB_LIBRARIES} Threads::Threads)

add_library(lighter STATIC src/lighter/main.cpp src/lighter/ErrorCorrection.cpp src/lighter/GetKmers.cpp)
set_source_files_properties(src/lighter/main.cpp PROPERTIES COMPILE_DEFINITIONS "main=main_lighter")
target_include_directories(lighter PRIVATE ${ZLIB_INCLUDE_DIRS})
target_link_libraries(lighter PUBLIC ${ZLIB_LIBRARIES} Threads::Threads)
add_subdirectory(src/minimap2)

add_library(edlib STATIC src/vendor/edlib/edlib.cpp)
target_include_directories(edlib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/vendor/edlib)

add_library(libsais STATIC src/vendor/libsais/src/libsais.c src/vendor/libsais/src/libsais64.c)
set_target_properties(libsais PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_compile_definitions(libsais PUBLIC LIBSAIS_OPENMP)
target_include_directories(libsais PUBLIC ${CMAKE_SOURCE_DIR}/src/vendor/libsais/include)
target_compile_options(libsais PRIVATE ${OpenMP_C_FLAGS})
target_link_libraries(libsais PUBLIC ${OpenMP_C_FLAGS})

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DXXH_INLINE_ALL -ftemplate-depth=3000")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wno-unused-function")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fprefetch-loop-arrays -funroll-loops")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D__XROOT__='\"${CMAKE_SOURCE_DIR}/src\"'")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D__XFILE__='\"$(subst ${CMAKE_SOURCE_DIR}/,,$(abspath $<))\"'")

set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${ZLIB_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")

set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
set(CMAKE_CXX_FLAGS_DEBUG "-g -ggdb -O1 -D_LIBCPP_DEBUG -D_GLIBCXX_DEBUG")

if (COVERAGE)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O0 --coverage")
endif (COVERAGE)

if (SANITIZER)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=address -fsanitize=leak -fsanitize=undefined")
endif (SANITIZER)

if (TSAN)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=thread")
endif (TSAN)


message(STATUS "Build type: ${CMAKE_BUILD_TYPE}: ${CMAKE_CXX_FLAGS}")

set(KLONG_CORE_SOURCE
        ${OTHER_SOURCE}
        ${ASMBL_SOURCE}
        ${IDBA_SOURCE}
        ${SDBG_SOURCE}
        ${LCASM_SOURCE}
        ${SEQ_SOURCE}
        ${CX1_SOURCE}
        ${TOOLKIT_SOURCE}
        ${BLOOM_FILTER_SOURCE})

add_library(klong_objects OBJECT ${KLONG_CORE_SOURCE})
target_include_directories(klong_objects PRIVATE ${ZLIB_INCLUDE_DIRS} src/vendor/libsais/include)
target_compile_definitions(klong_objects PRIVATE LIBSAIS_OPENMP)
add_executable(klong_core EXCLUDE_FROM_ALL src/native/core_entry.cpp $<TARGET_OBJECTS:klong_objects>)


if (STATIC_BUILD)
    # TODO dirty
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -Wl,--whole-archive -lpthread -Wl,--no-whole-archive -static")
    set_target_properties(klong_core PROPERTIES LINK_SEARCH_START_STATIC ON)
    set_target_properties(klong_core PROPERTIES LINK_SEARCH_END_STATIC ON)
endif (STATIC_BUILD)

target_link_libraries(klong_core ${ZLIB_LIBRARIES} flash lighter minimap2 libsais)

file(GLOB PIGZ_EMBED_DEPENDENCIES "${CMAKE_SOURCE_DIR}/src/pigz/*")
add_custom_command(
        OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/native_pigz.cpp
        COMMAND ${CMAKE_COMMAND}
                "-DENABLE_PIGZ=${BUNDLED_PIGZ}" "-DPIGZ_SOURCE=${CMAKE_SOURCE_DIR}/src/pigz"
                "-DPIGZ_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}/optional-pigz-native"
                "-DC_COMPILER=${CMAKE_C_COMPILER}" "-DZLIB_INCLUDE=${ZLIB_INCLUDE_DIR}"
                "-DZLIB_LIBRARY=${ZLIB_LIBRARY}" "-DSTATIC_PIGZ=${STATIC_BUILD}"
                "-DEXE_SUFFIX=${CMAKE_EXECUTABLE_SUFFIX}"
                "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/native_pigz.cpp"
                -P ${CMAKE_SOURCE_DIR}/cmake/embed_native_pigz.cmake
        DEPENDS ${CMAKE_SOURCE_DIR}/cmake/embed_native_pigz.cmake ${PIGZ_EMBED_DEPENDENCIES}
                ${CMAKE_CURRENT_BINARY_DIR}/CMakeCache.txt
        VERBATIM)

if(BUNDLED_GGCAT)
    find_program(KLONG_CARGO cargo HINTS "$ENV{HOME}/.cargo/bin")
    find_program(KLONG_PATCH patch)
    if(NOT KLONG_CARGO OR NOT KLONG_PATCH)
        message(FATAL_ERROR "GGCAT requires Rust/Cargo and patch. Use -DBUNDLED_GGCAT=OFF for a legacy-only build.")
    endif()
    set(GGCAT_VENDOR "${CMAKE_CURRENT_SOURCE_DIR}/src/vendor/ggcat")
    set(GGCAT_OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/klong-ggcat${CMAKE_EXECUTABLE_SUFFIX}")
    add_custom_command(
        OUTPUT "${GGCAT_OUTPUT}"
        COMMAND "${CMAKE_COMMAND}" "-DGGCAT_BUILD=${CMAKE_CURRENT_BINARY_DIR}/ggcat"
                "-DGGCAT_ARCHIVE=${GGCAT_VENDOR}/ggcat-2.2.0.tar.gz"
                "-DGGCAT_PATCH=${GGCAT_VENDOR}/edge-weights.patch"
                "-DGGCAT_OUTPUT=${GGCAT_OUTPUT}" "-DCARGO=${KLONG_CARGO}"
                "-DPATCH=${KLONG_PATCH}" "-DEXE_SUFFIX=${CMAKE_EXECUTABLE_SUFFIX}"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/build_ggcat.cmake"
        DEPENDS "${GGCAT_VENDOR}/ggcat-2.2.0.tar.gz" "${GGCAT_VENDOR}/edge-weights.patch"
                "${CMAKE_CURRENT_SOURCE_DIR}/cmake/build_ggcat.cmake"
        VERBATIM)
    add_custom_target(klong_ggcat ALL DEPENDS "${GGCAT_OUTPUT}")
    set(GGCAT_EMBED "${CMAKE_CURRENT_BINARY_DIR}/embedded_ggcat.cpp")
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/embedded_ggcat.cpp.in" "${GGCAT_EMBED}" @ONLY)
    set_property(SOURCE "${GGCAT_EMBED}" APPEND PROPERTY OBJECT_DEPENDS "${GGCAT_OUTPUT}")
endif()

add_executable(klong src/native/entry.cpp src/native/platform.cpp src/native/workflow.cpp
        src/native/end_anchors.cpp src/native/scaffolding.cpp
        ${CMAKE_CURRENT_BINARY_DIR}/native_pigz.cpp ${GGCAT_EMBED} $<TARGET_OBJECTS:klong_objects>)
if(BUNDLED_GGCAT)
    add_dependencies(klong klong_ggcat)
else()
    target_compile_definitions(klong PRIVATE KLONG_LEGACY_COUNTER_DEFAULT)
endif()
target_include_directories(klong PRIVATE ${ZLIB_INCLUDE_DIRS} ${BZIP2_INCLUDE_DIR})
target_compile_definitions(klong PRIVATE KLONG_TEST_DATA_DIR="${CMAKE_SOURCE_DIR}/test_data")
target_link_libraries(klong ${ZLIB_LIBRARIES} ${BZIP2_LIBRARIES} flash lighter minimap2 libsais edlib)
if(BUNDLED_SAMTOOLS)
    include(cmake/bundled_samtools.cmake)
endif()
if(STATIC_BUILD)
    set_target_properties(klong PROPERTIES LINK_SEARCH_START_STATIC ON LINK_SEARCH_END_STATIC ON)
endif()
add_custom_target(
        simple_test
        COMMAND $<TARGET_FILE:klong> --test -t 2 -o test-klong --force
        DEPENDS klong
        VERBATIM
)

add_executable(native_fastq_converter EXCLUDE_FROM_ALL tests/native_fastq_converter.cpp src/native/platform.cpp)
target_include_directories(native_fastq_converter PRIVATE ${ZLIB_INCLUDE_DIRS} ${BZIP2_INCLUDE_DIR})
target_link_libraries(native_fastq_converter ${ZLIB_LIBRARIES} ${BZIP2_LIBRARIES} Threads::Threads)

add_custom_target(flash_test
        COMMAND ${CMAKE_COMMAND} -E env
                "KLONG_TEST_FASTQ_CONVERTER=$<TARGET_FILE:native_fastq_converter>"
                "KLONG_TEST_PIGZ=${CMAKE_CURRENT_BINARY_DIR}/optional-pigz-native/pigz${CMAKE_EXECUTABLE_SUFFIX}"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_flash.py
        COMMAND ${CMAKE_COMMAND} -E env "MEGAHIT_TEST_NATIVE=$<TARGET_FILE:klong>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_native_workflow.py -k flash
        DEPENDS klong native_fastq_converter
        VERBATIM)

add_custom_target(minimap2_test
        COMMAND ${CMAKE_COMMAND} -E env
                "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_minimap2.py
        DEPENDS klong_core
        VERBATIM)

add_custom_target(contig_ends_test
        COMMAND ${CMAKE_COMMAND} -E env "MEGAHIT_TEST_NATIVE=$<TARGET_FILE:klong>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_native_workflow.py -k contig_end
        DEPENDS klong
        VERBATIM)

add_custom_target(end_consensus_test
        COMMAND ${CMAKE_COMMAND} -E env
                "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_end_consensus.py
        DEPENDS klong_core
        VERBATIM)

add_custom_target(reporting_test
        COMMAND ${CMAKE_COMMAND} -E env
                "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_reporting.py
        DEPENDS klong_core
        VERBATIM)

add_custom_target(query_merge_test
        COMMAND ${CMAKE_COMMAND} -E env
                "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_query_merge.py
        DEPENDS klong_core
        VERBATIM)

add_custom_target(pigz_test
        COMMAND python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_native_build.py
        VERBATIM)

add_custom_target(native_workflow_test
        COMMAND ${CMAKE_COMMAND} -E env "MEGAHIT_TEST_NATIVE=$<TARGET_FILE:klong>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_native_workflow.py
        DEPENDS klong
        VERBATIM)

add_custom_target(reduction_test
        COMMAND ${CMAKE_COMMAND} -E env "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_reduce.py
        DEPENDS klong_core
        VERBATIM)

add_custom_target(merge_dedup_test
        COMMAND ${CMAKE_COMMAND} -E env "MEGAHIT_TEST_CORE=$<TARGET_FILE:klong_core>"
                python3 -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests -p test_merge_dedup.py
        DEPENDS klong_core
        VERBATIM)

install(TARGETS klong DESTINATION bin)
install(DIRECTORY test_data DESTINATION share/${PROJECT_NAME})
