if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()
include(ExternalProject)

find_program(KLONG_SAMTOOLS_MAKE NAMES gmake make)
if(NOT KLONG_SAMTOOLS_MAKE)
    message(FATAL_ERROR "Bundled SAMtools requires GNU Make. Use -DBUNDLED_SAMTOOLS=OFF to use samtools on PATH.")
endif()
set(SAMTOOLS_MAKE "${KLONG_SAMTOOLS_MAKE}")
if(CMAKE_GENERATOR STREQUAL "Unix Makefiles")
    set(SAMTOOLS_MAKE "$(MAKE)")
endif()

set(SAMTOOLS_ENV ${CMAKE_COMMAND} -E env
    "CC=${CMAKE_C_COMPILER}" "AR=${CMAKE_AR}" "RANLIB=${CMAKE_RANLIB}")
ExternalProject_Add(klong_samtools
    PREFIX "${CMAKE_CURRENT_BINARY_DIR}/samtools"
    URL "${CMAKE_CURRENT_SOURCE_DIR}/src/vendor/samtools/samtools-1.25.tar.bz2"
    URL_HASH SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1
    BUILD_IN_SOURCE TRUE
    CONFIGURE_COMMAND ${CMAKE_COMMAND} -E chdir <SOURCE_DIR>/htslib-1.25
        ${SAMTOOLS_ENV} ./configure --disable-libcurl --disable-plugins
        --disable-bz2 --disable-lzma --without-libdeflate
    COMMAND ${SAMTOOLS_ENV} ./configure --without-curses --with-htslib=htslib-1.25
        --disable-configure-htslib
    BUILD_COMMAND ${SAMTOOLS_MAKE} -f Makefile
        -f "${CMAKE_CURRENT_SOURCE_DIR}/cmake/samtools-klong.mk" libklong_samtools.a
    BUILD_BYPRODUCTS <SOURCE_DIR>/libklong_samtools.a <SOURCE_DIR>/htslib-1.25/libhts.a
    INSTALL_COMMAND ""
)
ExternalProject_Add_StepDependencies(klong_samtools build "${CMAKE_CURRENT_SOURCE_DIR}/cmake/samtools-klong.mk")
ExternalProject_Get_Property(klong_samtools SOURCE_DIR)
add_dependencies(klong klong_samtools)
target_compile_definitions(klong PRIVATE KLONG_BUNDLED_SAMTOOLS)
target_link_libraries(klong "${SOURCE_DIR}/libklong_samtools.a" "${SOURCE_DIR}/htslib-1.25/libhts.a"
    ${ZLIB_LIBRARIES} Threads::Threads m)

install(FILES "${SOURCE_DIR}/LICENSE" DESTINATION share/${PROJECT_NAME}/licenses RENAME SAMtools.txt)
install(FILES "${SOURCE_DIR}/htslib-1.25/LICENSE" DESTINATION share/${PROJECT_NAME}/licenses RENAME HTSlib.txt)
install(FILES "${SOURCE_DIR}/htslib-1.25/htscodecs/LICENSE.md" DESTINATION share/${PROJECT_NAME}/licenses RENAME htscodecs.md)
install(FILES "${SOURCE_DIR}/lz4/LICENSE" DESTINATION share/${PROJECT_NAME}/licenses RENAME LZ4.txt)
