cmake_minimum_required(VERSION 3.15)
project(sigpro VERSION 0.42 LANGUAGES C)

include(GNUInstallDirs)
include(CTest)

option(SIGPRO_BUILD_SHARED "Build shared sigpro library" ON)
option(SIGPRO_BUILD_STATIC "Build static sigpro library" ON)
option(SIGPRO_BUILD_TESTS "Build C and Python tests" ON)
option(SIGPRO_USE_ZLIB "Enable compressed MAT v5 support via system zlib" OFF)

set(SIGPRO_SOURCES
    anafilt.c
    cdb.c
    chirp.c
    convert.c
    crfft.c
    fft.c
    fftfilt.c
    filter.c
    fmins.c
    fminsearch.c
    freqshape.c
    interp.c
    linspace.c
    matvar.c
    rand.c
    randflat.c
    rcfft.c
    scalar.c
    tictoc.c
    vector.c
    version.c
    wavrw.c
    window.c
)

set(SIGPRO_LINK_LIBS "")
if(NOT WIN32)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        list(APPEND SIGPRO_LINK_LIBS "${MATH_LIBRARY}")
    endif()
endif()

if(SIGPRO_USE_ZLIB)
    find_package(ZLIB REQUIRED)
    list(APPEND SIGPRO_LINK_LIBS ZLIB::ZLIB)
endif()

add_library(sigpro_obj OBJECT ${SIGPRO_SOURCES})
set_target_properties(sigpro_obj PROPERTIES
    POSITION_INDEPENDENT_CODE ON
)
target_include_directories(sigpro_obj PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
if(WIN32)
    target_compile_definitions(sigpro_obj PUBLIC WIN32 _CRT_SECURE_NO_WARNINGS)
endif()
if(SIGPRO_USE_ZLIB)
    target_compile_definitions(sigpro_obj PRIVATE ZLIB)
endif()
if(MSVC)
    target_compile_options(sigpro_obj PRIVATE /W3)
else()
    target_compile_options(sigpro_obj PRIVATE -Wall)
endif()

set(SIGPRO_INSTALL_TARGETS "")

if(SIGPRO_BUILD_STATIC)
    add_library(sigpro_static STATIC $<TARGET_OBJECTS:sigpro_obj>)
    if(WIN32)
        set_target_properties(sigpro_static PROPERTIES OUTPUT_NAME sigpro_static)
    else()
        set_target_properties(sigpro_static PROPERTIES OUTPUT_NAME sigpro)
    endif()
    target_include_directories(sigpro_static PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    )
    if(WIN32)
        target_compile_definitions(sigpro_static PUBLIC WIN32 _CRT_SECURE_NO_WARNINGS)
    endif()
    target_link_libraries(sigpro_static PUBLIC ${SIGPRO_LINK_LIBS})
    list(APPEND SIGPRO_INSTALL_TARGETS sigpro_static)
endif()

if(SIGPRO_BUILD_SHARED)
    add_library(sigpro SHARED $<TARGET_OBJECTS:sigpro_obj>)
    set_target_properties(sigpro PROPERTIES
        OUTPUT_NAME sigpro
        VERSION ${PROJECT_VERSION}
        SOVERSION 0
        WINDOWS_EXPORT_ALL_SYMBOLS ON
    )
    target_include_directories(sigpro PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    )
    if(WIN32)
        target_compile_definitions(sigpro PUBLIC WIN32 _CRT_SECURE_NO_WARNINGS)
    endif()
    target_link_libraries(sigpro PUBLIC ${SIGPRO_LINK_LIBS})
    list(APPEND SIGPRO_INSTALL_TARGETS sigpro)
endif()

if(SIGPRO_BUILD_STATIC)
    set(SIGPRO_DEFAULT_LIB sigpro_static)
elseif(SIGPRO_BUILD_SHARED)
    set(SIGPRO_DEFAULT_LIB sigpro)
else()
    message(FATAL_ERROR "At least one of SIGPRO_BUILD_STATIC or SIGPRO_BUILD_SHARED must be ON")
endif()

# Command-line MAT-file reader utility
add_executable(rdmat rdmat.c)
target_link_libraries(rdmat PRIVATE ${SIGPRO_DEFAULT_LIB})
list(APPEND SIGPRO_INSTALL_TARGETS rdmat)

# Test suite
if(BUILD_TESTING AND SIGPRO_BUILD_TESTS)
    set(SIGPRO_TEST_WORKDIR "${CMAKE_CURRENT_BINARY_DIR}/test_run")
    file(MAKE_DIRECTORY "${SIGPRO_TEST_WORKDIR}/test")
    file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/test/grab.wav"
         DESTINATION "${SIGPRO_TEST_WORKDIR}/test")

    set(SIGPRO_TESTS
        tst_shp
        tst_src
        tst_fft
        tst_mat
        tst_wav
        tst_afd
        tst_bbf
        tst_xfr
        tst_min
        tst_cpx
        tst_tb
    )

    foreach(test_name IN LISTS SIGPRO_TESTS)
        add_executable(${test_name} "${test_name}.c")
        target_link_libraries(${test_name} PRIVATE ${SIGPRO_DEFAULT_LIB})
        add_test(
            NAME ${test_name}
            COMMAND ${test_name}
            WORKING_DIRECTORY "${SIGPRO_TEST_WORKDIR}"
        )
    endforeach()

    if(SIGPRO_BUILD_SHARED)
        find_program(SIGPRO_PYTHON NAMES python3 python)
        if(NOT SIGPRO_PYTHON)
            find_package(Python3 COMPONENTS Interpreter QUIET)
            if(Python3_Interpreter_FOUND)
                set(SIGPRO_PYTHON "${Python3_EXECUTABLE}")
            endif()
        endif()
        if(SIGPRO_PYTHON)
            execute_process(
                COMMAND "${SIGPRO_PYTHON}" -c "import numpy"
                RESULT_VARIABLE _numpy_check
                OUTPUT_QUIET
                ERROR_QUIET
            )
            if(_numpy_check EQUAL 0)
                add_test(
                    NAME python_bindings
                    COMMAND "${SIGPRO_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/python/test_sigpro.py"
                )
                set_tests_properties(python_bindings PROPERTIES
                    ENVIRONMENT "SIGPRO_LIB_PATH=$<TARGET_FILE:sigpro>"
                )
            endif()
        endif()
    endif()
endif()

# Install rules
install(TARGETS ${SIGPRO_INSTALL_TARGETS}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(FILES sigpro.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
