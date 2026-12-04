cmake_minimum_required(VERSION 3.21)
project(keel_dicom VERSION 1.0.0 LANGUAGES CXX)

option(KEEL_DICOM_NO_EXCEPTIONS_RTTI "Compile keel_dicom without C++ exceptions and RTTI" OFF)
option(KEEL_DICOM_WARNINGS_AS_ERRORS "Treat compiler warnings as errors in keel_dicom" ${PROJECT_IS_TOP_LEVEL})
option(KEEL_DICOM_BUILD_TESTS "Build keel_dicom unit tests and header purity checks" ${PROJECT_IS_TOP_LEVEL})
option(KEEL_DICOM_UNITY_BUILD "Enable unity build on keel_dicom" OFF)

if(NOT TARGET keel::keel)
    find_package(keel QUIET CONFIG)
endif()
if(NOT TARGET keel::keel)
    include(FetchContent)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../keel/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL)
        set(FETCHCONTENT_SOURCE_DIR_KEEL "${CMAKE_CURRENT_SOURCE_DIR}/../keel" CACHE PATH "Local keel checkout")
    endif()
    if(KEEL_DICOM_NO_EXCEPTIONS_RTTI)
        set(KEEL_NO_EXCEPTIONS_RTTI ON CACHE BOOL "" FORCE)
    endif()
    FetchContent_Declare(
        keel
        GIT_REPOSITORY https://github.com/keelcpp/keel.git
        GIT_TAG        c9930aa5887865c84c64091fdee76207a967f14b
    )
    FetchContent_MakeAvailable(keel)
endif()

if(NOT TARGET keel::compress)
    find_package(keel_compress QUIET CONFIG)
    if(TARGET keel::keel_compress AND NOT TARGET keel::compress)
        add_library(keel::compress ALIAS keel::keel_compress)
    endif()
endif()
if(NOT TARGET keel::compress)
    include(FetchContent)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../compress/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL_COMPRESS)
        set(FETCHCONTENT_SOURCE_DIR_KEEL_COMPRESS "${CMAKE_CURRENT_SOURCE_DIR}/../compress" CACHE PATH "Local keel_compress checkout")
    endif()
    set(KEEL_COMPRESS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    if(KEEL_DICOM_NO_EXCEPTIONS_RTTI)
        set(KEEL_COMPRESS_NO_EXCEPTIONS_RTTI ON CACHE BOOL "" FORCE)
    endif()
    FetchContent_Declare(
        keel_compress
        GIT_REPOSITORY https://github.com/keelcpp/compress.git
        GIT_TAG        c9057558faf45c19454d57d8b1f0ec108646c6b3
    )
    FetchContent_MakeAvailable(keel_compress)
endif()

if(NOT TARGET keel::imagefile)
    find_package(keel_imagefile QUIET CONFIG)
    if(TARGET keel::keel_imagefile AND NOT TARGET keel::imagefile)
        add_library(keel::imagefile ALIAS keel::keel_imagefile)
    endif()
endif()
if(NOT TARGET keel::imagefile)
    include(FetchContent)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../imagefile/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL_IMAGEFILE)
        set(FETCHCONTENT_SOURCE_DIR_KEEL_IMAGEFILE "${CMAKE_CURRENT_SOURCE_DIR}/../imagefile" CACHE PATH "Local keel_imagefile checkout")
    endif()
    set(KEEL_IMAGEFILE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    if(KEEL_DICOM_NO_EXCEPTIONS_RTTI)
        set(KEEL_IMAGEFILE_NO_EXCEPTIONS_RTTI ON CACHE BOOL "" FORCE)
    endif()
    FetchContent_Declare(
        keel_imagefile
        GIT_REPOSITORY https://github.com/keelcpp/imagefile.git
        GIT_TAG        95388de076bdf50b86f02ae7c67af7ee1cf97d54
    )
    FetchContent_MakeAvailable(keel_imagefile)
endif()

set(KEEL_DICOM_SOURCES
    src/dicom_dict.cpp
    src/dicom.cpp
)

add_library(keel_dicom STATIC ${KEEL_DICOM_SOURCES})
add_library(keel::dicom ALIAS keel_dicom)

target_link_libraries(keel_dicom
    PUBLIC  keel::keel
    PRIVATE keel::compress keel::imagefile
)

target_compile_features(keel_dicom PUBLIC cxx_std_20)
set_target_properties(keel_dicom PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)

if(KEEL_DICOM_UNITY_BUILD)
    set_target_properties(keel_dicom PROPERTIES UNITY_BUILD ON)
endif()

target_include_directories(keel_dicom
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
)

if(MSVC)
    target_compile_options(keel_dicom PRIVATE /bigobj)
    if(KEEL_DICOM_NO_EXCEPTIONS_RTTI)
        string(REGEX REPLACE "/EH[a-z]+" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
        string(REGEX REPLACE "/GR" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
        target_compile_options(keel_dicom PUBLIC /EHs-c- /GR-)
        target_compile_definitions(keel_dicom PUBLIC _HAS_EXCEPTIONS=0)
    endif()
else()
    if(KEEL_DICOM_NO_EXCEPTIONS_RTTI)
        target_compile_options(keel_dicom PUBLIC -fno-exceptions -fno-rtti)
    endif()
endif()

if(KEEL_DICOM_BUILD_TESTS)
    enable_testing()
endif()

keel_enforce_guidelines(keel_dicom
    SCOPE ALL
    BAN_STL ON
    BAN_RAW_INTS ALL
    BAN_RAW_FLOATS ALL
    BAN_ARITHMETIC_STATIC_CAST ALL
    ALLOW_STDEXCEPT OFF
    HEADERS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/include"
    SCAN_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/src"
    STANDALONE_HEADERS ${KEEL_DICOM_BUILD_TESTS}
    TEST_NAME test_guidelines_headers
    WARNINGS ON
    WARNINGS_AS_ERRORS ${KEEL_DICOM_WARNINGS_AS_ERRORS}
)

include(CMakePackageConfigHelpers)
install(TARGETS keel_dicom EXPORT keel_dicomTargets
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
)
install(DIRECTORY include/keel DESTINATION include)
install(EXPORT keel_dicomTargets
    FILE keel_dicomTargets.cmake
    NAMESPACE keel::
    DESTINATION lib/cmake/keel_dicom
)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/keel_dicomConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/keel_dicomConfig.cmake"
    INSTALL_DESTINATION lib/cmake/keel_dicom
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/keel_dicomConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/keel_dicomConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/keel_dicomConfigVersion.cmake"
    DESTINATION lib/cmake/keel_dicom
)

if(KEEL_DICOM_BUILD_TESTS)
    add_executable(test_dicom tests/test_dicom.cpp)
    target_link_libraries(test_dicom PRIVATE keel::dicom keel::compress keel::imagefile)
    keel_enforce_guidelines(test_dicom
        SCOPE ALL
        BAN_STL ON
        BAN_RAW_INTS ALL
        BAN_RAW_FLOATS ALL
        BAN_ARITHMETIC_STATIC_CAST ALL
        ALLOW_STDEXCEPT OFF
        WARNINGS ON
        WARNINGS_AS_ERRORS ${KEEL_DICOM_WARNINGS_AS_ERRORS}
    )
    add_test(NAME test_dicom COMMAND test_dicom)

    get_target_property(KEEL_CORE_INC_DIRS keel::keel INTERFACE_INCLUDE_DIRECTORIES)
    set(KEEL_CORE_INC_CLEAN "")
    foreach(IDIR IN LISTS KEEL_CORE_INC_DIRS)
        string(REGEX REPLACE "\\$<BUILD_INTERFACE:([^>]+)>" "\\1" IDIR_STRIPPED "${IDIR}")
        if(NOT IDIR_STRIPPED MATCHES "\\$<INSTALL_INTERFACE:" AND EXISTS "${IDIR_STRIPPED}")
            list(APPEND KEEL_CORE_INC_CLEAN "${IDIR_STRIPPED}")
        endif()
    endforeach()
    string(REPLACE ";" "|" KEEL_DEP_INC_JOINED "${KEEL_CORE_INC_CLEAN}")
    string(REPLACE ";" "|" KEEL_STD_INC_JOINED "${CMAKE_CXX_STANDARD_INCLUDE_DIRECTORIES}")

    add_test(
        NAME test_header_purity
        COMMAND ${CMAKE_COMMAND}
            "-DKEEL_INCLUDE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/include"
            "-DKEEL_DEP_INC_DIRS=${KEEL_DEP_INC_JOINED}"
            "-DCOMPILER_PATH=${CMAKE_CXX_COMPILER}"
            "-DCOMPILER_ID=${CMAKE_CXX_COMPILER_ID}"
            "-DSTD_INC_DIRS=${KEEL_STD_INC_JOINED}"
            "-DCMAKE_BINARY_DIR=${CMAKE_CURRENT_BINARY_DIR}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckHeaderPurity.cmake"
    )
endif()
