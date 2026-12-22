cmake_minimum_required(VERSION 3.16)
project(CageDeformerMaya LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(APPLE)
    set(CMAKE_MACOSX_RPATH ON)
endif()

# Auto-detect Autodesk Maya installation (Maya 2016 - 2027)
set(MAYA_VERSION "" CACHE STRING "Maya version (e.g. 2027, 2024, 2020, 2016)")
set(MAYA_LOCATION "" CACHE PATH "Path to Autodesk Maya installation")

set(_MAYA_VERSIONS 2027 2026 2025 2024 2023 2022 2020 2019 2018 2017 2016 2015 2014)
if(NOT MAYA_LOCATION)
    if(MAYA_VERSION)
        set(_SEARCH_VERS ${MAYA_VERSION})
    else()
        set(_SEARCH_VERS ${_MAYA_VERSIONS})
    endif()
    foreach(_v IN LISTS _SEARCH_VERS)
        if(WIN32 AND EXISTS "C:/Program Files/Autodesk/Maya${_v}/include/maya/MFnPlugin.h")
            set(MAYA_LOCATION "C:/Program Files/Autodesk/Maya${_v}")
            set(MAYA_VERSION "${_v}")
            break()
        elseif(APPLE AND EXISTS "/Applications/Autodesk/maya${_v}/devkit/include/maya/MFnPlugin.h")
            set(MAYA_LOCATION "/Applications/Autodesk/maya${_v}")
            set(MAYA_VERSION "${_v}")
            break()
        elseif(APPLE AND EXISTS "/Applications/Autodesk/maya${_v}/include/maya/MFnPlugin.h")
            set(MAYA_LOCATION "/Applications/Autodesk/maya${_v}")
            set(MAYA_VERSION "${_v}")
            break()
        elseif(UNIX AND NOT APPLE AND EXISTS "/usr/autodesk/maya${_v}/include/maya/MFnPlugin.h")
            set(MAYA_LOCATION "/usr/autodesk/maya${_v}")
            set(MAYA_VERSION "${_v}")
            break()
        endif()
    endforeach()
endif()

if(NOT MAYA_LOCATION)
    message(FATAL_ERROR "Autodesk Maya SDK not found. Pass -DMAYA_LOCATION=... or -DMAYA_VERSION=2027.")
endif()

if(NOT MAYA_VERSION)
    string(REGEX MATCH "20[0-9][0-9]" MAYA_VERSION "${MAYA_LOCATION}")
endif()

message(STATUS "Using Maya ${MAYA_VERSION} at ${MAYA_LOCATION}")

if(EXISTS "${MAYA_LOCATION}/include/maya/MFnPlugin.h")
    set(MAYA_INCLUDE_DIR "${MAYA_LOCATION}/include")
elseif(EXISTS "${MAYA_LOCATION}/devkit/include/maya/MFnPlugin.h")
    set(MAYA_INCLUDE_DIR "${MAYA_LOCATION}/devkit/include")
else()
    message(FATAL_ERROR "Could not locate Maya include directory under ${MAYA_LOCATION}")
endif()

if(WIN32)
    set(MAYA_LIB_DIR "${MAYA_LOCATION}/lib")
    set(MAYA_PLUGIN_SUFFIX ".mll")
elseif(APPLE)
    if(EXISTS "${MAYA_LOCATION}/Maya.app/Contents/MacOS/libOpenMaya.dylib")
        set(MAYA_LIB_DIR "${MAYA_LOCATION}/Maya.app/Contents/MacOS")
    elseif(EXISTS "${MAYA_LOCATION}/lib/libOpenMaya.dylib")
        set(MAYA_LIB_DIR "${MAYA_LOCATION}/lib")
    else()
        set(MAYA_LIB_DIR "${MAYA_LOCATION}/Maya.app/Contents/MacOS")
    endif()
    set(MAYA_PLUGIN_SUFFIX ".bundle")
else()
    set(MAYA_LIB_DIR "${MAYA_LOCATION}/lib")
    set(MAYA_PLUGIN_SUFFIX ".so")
endif()

# Locate Eigen3 (with automatic FetchContent fallback)
find_package(Eigen3 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
    find_path(EIGEN3_INCLUDE_DIR Eigen/Dense HINTS
        "$ENV{EIGEN3_INCLUDE_DIR}"
        "$ENV{CONDA_PREFIX}/Library/include/eigen3"
        "$ENV{USERPROFILE}/miniconda3/Library/include/eigen3"
        "$ENV{USERPROFILE}/anaconda3/Library/include/eigen3"
        "/opt/homebrew/include/eigen3"
        "/usr/local/include/eigen3"
        "/usr/include/eigen3"
        "C:/usr/include/eigen"
    )
    if(NOT EIGEN3_INCLUDE_DIR)
        include(FetchContent)
        FetchContent_Declare(
            eigen
            GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
            GIT_TAG 3.4.0
            GIT_SHALLOW TRUE
        )
        set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
        set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
        set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
        FetchContent_MakeAvailable(eigen)
    endif()
endif()

if(APPLE)
    option(MAYA_ENABLE_OPENMP "Enable OpenMP if available" OFF)
else()
    option(MAYA_ENABLE_OPENMP "Enable OpenMP if available" ON)
endif()
if(MAYA_ENABLE_OPENMP)
    find_package(OpenMP QUIET)
endif()

set(MAYA_OUTPUT_DIR "${CMAKE_BINARY_DIR}/plug-ins/${MAYA_VERSION}" CACHE PATH "Directory for built Maya plugins")

function(add_maya_plugin target_name)
    add_library(${target_name} MODULE ${ARGN})
    set_target_properties(${target_name} PROPERTIES
        PREFIX ""
        SUFFIX "${MAYA_PLUGIN_SUFFIX}"
        RUNTIME_OUTPUT_DIRECTORY "${MAYA_OUTPUT_DIR}"
        RUNTIME_OUTPUT_DIRECTORY_RELEASE "${MAYA_OUTPUT_DIR}"
        RUNTIME_OUTPUT_DIRECTORY_DEBUG "${MAYA_OUTPUT_DIR}"
        LIBRARY_OUTPUT_DIRECTORY "${MAYA_OUTPUT_DIR}"
        LIBRARY_OUTPUT_DIRECTORY_RELEASE "${MAYA_OUTPUT_DIR}"
        LIBRARY_OUTPUT_DIRECTORY_DEBUG "${MAYA_OUTPUT_DIR}"
    )
    target_include_directories(${target_name} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include" "${CMAKE_CURRENT_SOURCE_DIR}/src" "${MAYA_INCLUDE_DIR}")
    target_link_directories(${target_name} PRIVATE "${MAYA_LIB_DIR}")
    if(TARGET Eigen3::Eigen)
        target_link_libraries(${target_name} PRIVATE Eigen3::Eigen)
    elseif(EIGEN3_INCLUDE_DIR)
        target_include_directories(${target_name} PRIVATE "${EIGEN3_INCLUDE_DIR}")
    endif()
    if(OpenMP_CXX_FOUND)
        target_link_libraries(${target_name} PRIVATE OpenMP::OpenMP_CXX)
    endif()
    if(WIN32 OR APPLE OR EXISTS "${MAYA_LIB_DIR}/libOpenMaya.so")
        target_link_libraries(${target_name} PRIVATE OpenMaya OpenMayaAnim Foundation)
    endif()
    if(WIN32)
        target_compile_definitions(${target_name} PRIVATE NT_PLUGIN REQUIRE_IOSTREAM _BOOL _WINDLL _WIN64 _DISABLE_CONSTEXPR_MUTEX_CONSTRUCTOR $<$<CONFIG:Release>:NDEBUG>)
        target_compile_options(${target_name} PRIVATE /bigobj /d2FH4- $<$<CONFIG:Release>:/O2> /W3 /wd4244 /wd4267 /wd4996)
        target_link_options(${target_name} PRIVATE /export:initializePlugin /export:uninitializePlugin)
    elseif(APPLE)
        target_compile_definitions(${target_name} PRIVATE OSMac_ OSMacOSX_ OSMac_MachO_ MAC_PLUGIN REQUIRE_IOSTREAM _BOOL NDEBUG)
        target_compile_options(${target_name} PRIVATE -O2 -fno-gnu-keywords -fPIC)
        target_link_options(${target_name} PRIVATE -headerpad_max_install_names "-Wl,-executable_path,${MAYA_LIB_DIR}")
    else()
        if(MAYA_VERSION AND MAYA_VERSION LESS 2025)
            set(_MAYA_GLIBCXX_ABI "_GLIBCXX_USE_CXX11_ABI=0")
        else()
            set(_MAYA_GLIBCXX_ABI "_GLIBCXX_USE_CXX11_ABI=1")
        endif()
        target_compile_definitions(${target_name} PRIVATE LINUX OSLinux_ REQUIRE_IOSTREAM _BOOL NDEBUG ${_MAYA_GLIBCXX_ABI})
        target_compile_options(${target_name} PRIVATE -O2 -fPIC -fno-gnu-keywords)
        target_link_options(${target_name} PRIVATE "-Wl,--exclude-libs,ALL" "-Wl,--allow-shlib-undefined" "-Wl,-rpath-link,${MAYA_LIB_DIR}")
    endif()
endfunction()

add_maya_plugin(cageDeformer src/cageDeformer.cpp)
add_maya_plugin(cageDeformerARAP src/cageDeformerARAP.cpp)
