include(CheckCXXCompilerFlag)

unset(COMPILER_SUPPORTS_MARCH_NATIVE CACHE)
check_cxx_compiler_flag(-march=native COMPILER_SUPPORTS_MARCH_NATIVE)

if(COMPILER_SUPPORTS_MARCH_NATIVE)
    add_compile_options(-march=native)
endif()
