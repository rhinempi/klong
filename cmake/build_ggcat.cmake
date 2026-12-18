file(MAKE_DIRECTORY "${GGCAT_BUILD}")
file(REMOVE_RECURSE "${GGCAT_BUILD}/ggcat-2.2.0")
execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xzf "${GGCAT_ARCHIVE}"
                WORKING_DIRECTORY "${GGCAT_BUILD}" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "Could not extract GGCAT 2.2.0")
endif()
set(source "${GGCAT_BUILD}/ggcat-2.2.0")
execute_process(COMMAND "${PATCH}" -p1 -i "${GGCAT_PATCH}"
                WORKING_DIRECTORY "${source}" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "Could not apply the GGCAT edge-weight patch")
endif()
execute_process(COMMAND "${CMAKE_COMMAND}" -E env "CARGO_TARGET_DIR=${GGCAT_BUILD}/target"
                "${CARGO}" build --release --locked -p ggcat_cmdline
                WORKING_DIRECTORY "${source}" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "Could not build the GGCAT edge exporter")
endif()
configure_file("${GGCAT_BUILD}/target/release/ggcat${EXE_SUFFIX}" "${GGCAT_OUTPUT}" COPYONLY)
