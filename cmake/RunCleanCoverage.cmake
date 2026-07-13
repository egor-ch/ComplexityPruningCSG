# Removes outdated code coverage profile data

file(GLOB_RECURSE GCDA_FILES "${CMAKE_BINARY_DIR}/*.gcda")
if(NOT GCDA_FILES STREQUAL "")
    file(REMOVE ${GCDA_FILES})
endif()
