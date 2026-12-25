cmake_minimum_required(VERSION 3.12)
project(GeneralModule LANGUAGES Fortran)

set(CMAKE_Fortran_STANDARD 2008)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)

# 编译优化与告警参数
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp")
    add_compile_options(-O3 -fPIC -Wall -Wextra)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    add_compile_options(-O3 -fPIC)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "NVIDIA|PGI")
    # NVHPC nvfortran: 源文件含预处理指令 (mod_gpu_fft.f90 的编译期守卫)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Mpreprocess")
    add_compile_options(-O2 -fPIC)
endif()

# GPU: nvfortran + OpenACC + cuFFT (sop_apply_3d 等核卸载; fft_2d 走 cuFFT 后端)
option(ENABLE_GPU "Enable OpenACC offload + cuFFT / cuBLAS backends (requires nvfortran / NVHPC SDK)" OFF)
if(ENABLE_GPU)
    if(NOT CMAKE_Fortran_COMPILER_ID MATCHES "NVIDIA|PGI")
        message(FATAL_ERROR "ENABLE_GPU requires nvfortran (NVHPC SDK); gfortran has no nvptx offload")
    endif()
    # 同时作用于编译与链接 (cuFFT 需 -cudalib=cufft; SOP 设备路径的 GEMM 后端需
    # -DGM_HAVE_CUBLAS -cudalib=cublas, 缺省时退回手写 OpenACC 内核)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS")
    message(STATUS "GPU enabled for GeneralModule (OpenACC + cuFFT backend)")
endif()

# 统一模块输出目录与输出路径
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/include)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/bin)

# 源文件发现
file(GLOB SRC_FILES "src/*.f90")

# 使用 OBJECT 库单次编译 Fortran 源代码，彻底杜绝并行编译时的 .mod 写入竞争冲突
add_library(GeneralModule_obj OBJECT ${SRC_FILES})
set_target_properties(GeneralModule_obj PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}
)
target_include_directories(GeneralModule_obj PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
)

# 生成静态库与动态共享库
add_library(GeneralModule_static STATIC $<TARGET_OBJECTS:GeneralModule_obj>)
set_target_properties(GeneralModule_static PROPERTIES OUTPUT_NAME "general_module")

add_library(GeneralModule_shared SHARED $<TARGET_OBJECTS:GeneralModule_obj>)
set_target_properties(GeneralModule_shared PROPERTIES OUTPUT_NAME "general_module")

target_include_directories(GeneralModule_static PUBLIC 
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    $<INSTALL_INTERFACE:include>
)
target_include_directories(GeneralModule_shared PUBLIC 
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    $<INSTALL_INTERFACE:include>
)

# OpenMP 共享内存多线程支持 (针对服务器多核高性能计算)
option(ENABLE_OPENMP "Enable OpenMP parallelization for server multi-core acceleration" OFF)
if(ENABLE_OPENMP)
    find_package(OpenMP COMPONENTS Fortran)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(GeneralModule_obj PUBLIC OpenMP::OpenMP_Fortran)
        target_link_libraries(GeneralModule_static PUBLIC OpenMP::OpenMP_Fortran)
        target_link_libraries(GeneralModule_shared PUBLIC OpenMP::OpenMP_Fortran)
        message(STATUS "OpenMP enabled for GeneralModule (multi-core acceleration active)")
    else()
        message(WARNING "OpenMP requested but Fortran OpenMP support not found; building single-threaded")
    endif()
endif()

# 性能基准可执行文件 (不注册为测试; 见 Makefile bench 目标与 §8.8)
if(BUILD_BENCHMARKS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/bench_kernels.f90")
    add_executable(bench_kernels benchmarks/bench_kernels.f90)
    target_include_directories(bench_kernels PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${CMAKE_Fortran_MODULE_DIRECTORY}
    )
    target_link_libraries(bench_kernels PRIVATE GeneralModule_static)
endif()

# 单元测试构建配置 (41 个单元测试套件)
include(CTest)
if(BUILD_TESTING)
    file(GLOB TEST_SOURCES "tests/*.f90")
    foreach(TEST_SRC ${TEST_SOURCES})
        get_filename_component(TEST_NAME ${TEST_SRC} NAME_WE)
        add_executable(${TEST_NAME} ${TEST_SRC})
        target_include_directories(${TEST_NAME} PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src
            ${CMAKE_Fortran_MODULE_DIRECTORY}
        )
        target_link_libraries(${TEST_NAME} PRIVATE GeneralModule_static)
        add_test(NAME ${TEST_NAME} COMMAND ${TEST_NAME})
        # 测试数据 (fixtures) 定位: 注入源码根目录环境变量
        set_tests_properties(${TEST_NAME} PROPERTIES
            ENVIRONMENT "GM_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}")
    endforeach()
endif()

# 示例程序构建配置 (36 个前沿物理应用示例)
option(BUILD_EXAMPLES "Build physics examples" ON)
option(BUILD_BENCHMARKS "Build the kernel performance benchmark" ON)
if(BUILD_EXAMPLES)
    file(GLOB EXAMPLE_SOURCES "examples/*.f90")
    foreach(EX_SRC ${EXAMPLE_SOURCES})
        get_filename_component(EX_NAME ${EX_SRC} NAME_WE)
        add_executable(${EX_NAME} ${EX_SRC})
        target_include_directories(${EX_NAME} PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src
            ${CMAKE_Fortran_MODULE_DIRECTORY}
        )
        target_link_libraries(${EX_NAME} PRIVATE GeneralModule_static)
    endforeach()
endif()

# Python 伴侣包测试（pygenmod）：仅在找到 Python3 + numpy + scipy 时注册
option(ENABLE_PYTHON_TESTS "Run pygenmod unit tests via CTest" ON)
if(ENABLE_PYTHON_TESTS)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        execute_process(
            COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy, matplotlib"
            RESULT_VARIABLE _py_deps_result
            OUTPUT_QUIET ERROR_QUIET
        )
        if(_py_deps_result EQUAL 0)
            add_test(NAME pygenmod_unit_tests
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_pygenmod.py
                WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/python)
            set_tests_properties(pygenmod_unit_tests PROPERTIES
                ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python")
            message(STATUS "pygenmod tests registered in CTest")
        else()
            message(STATUS "numpy/scipy/matplotlib not available; pygenmod tests skipped")
        endif()
    endif()
endif()

# 安装目标规范
install(TARGETS GeneralModule_static GeneralModule_shared
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
    DESTINATION include
    FILES_MATCHING PATTERN "*.mod"
)
