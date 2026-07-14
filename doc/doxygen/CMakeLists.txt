find_package(Doxygen REQUIRED dot)

if(NOT DOXYGEN_FOUND)
    message(FATAL_ERROR "Doxygen is needed to build the documentation.")
endif()

#
# Download tagfiles.
#
set(CPPREF_FILE "cppreference-doxygen-web.tag.xml")
set(CPPREF_URL "http://upload.cppreference.com/mwiki/images/f/f8")
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/download/${CPPREF_FILE}")
    message(STATUS "Download C++ doxygen tags from cppreference.com")
    file(DOWNLOAD "${CPPREF_URL}/${CPPREF_FILE}"
         "${CMAKE_CURRENT_SOURCE_DIR}/download/${CPPREF_FILE}"
    )
endif()

#
# Configure `make doc` command.
#
set(DOXYGEN_WARN_AS_ERROR YES)
set(DOXYGEN_WARN_NO_PARAMDOC YES)
set(DOXYGEN_HTML_TIMESTAMP YES)
set(DOXYGEN_GENERATE_TREEVIEW YES)
# Do not document friendships
set(DOXYGEN_HIDE_FRIEND_COMPOUNDS YES)
# Allow template specialization of external classes
set(DOXYGEN_HIDE_UNDOC_CLASSES YES)
# Enable recognition of smart pointers as relationship
set(DOXYGEN_BUILTIN_STL_SUPPORT YES)
set(DOXYGEN_MACRO_EXPANSION YES)
set(DOXYGEN_INCLUDE_PATH "${CSGP_SOURCE_DIR}")
set(DOXYGEN_EXCLUDE_SYMBOLS detail CSGP_DETAIL_* _* BOOST_*)
set(DOXYGEN_PREDEFINED "BOOST_PP_LIST_FOR_EACH_PRODUCT()")
set(DOXYGEN_EXCLUDE_PATTERNS _*.h)
list(APPEND DOXYGEN_TAGFILES
     ${PROJECT_SOURCE_DIR}/doc/doxygen/download/${CPPREF_FILE}=http://en.cppreference.com/w/
)

# 1. Transform the GitHub Flavored Markdown to the Doxygen Markdown Extension on Fenced Code Blocks.
# 2. Skip private GitLab links in Markdown files since they require a login to GitLab.
set(DOXYGEN_INPUT_FILTER
    "     \
    sed 's/```c++/```{.cpp}/;  \
    /!\\[pipeline status\\]/d; \
    /!\\[coverage report\\]/d; \
    /!\\[latest release\\]/d; \
'"
)

doxygen_add_docs(doc ${PROJECT_SOURCE_DIR}/src COMMENT "Generating API documentation with Doxygen")

#
# Configure `make install` command.
#
install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/html DESTINATION share/doc)
