# ==============================================================================
# GeneralModule - Modern Fortran Computational Physics Framework
# Makefile for compilation, testing, and maintenance
# ==============================================================================

FC := gfortran
# Xcode 命令行工具路径只在 macOS 上才有意义。在 Linux/Windows 上无条件导出该
# 变量会污染所有子进程环境（并可能误导依赖该变量的工具链），因此按平台条件设置；
# 用户仍可用命令行变量覆盖。
ifeq ($(shell uname -s),Darwin)
export DEVELOPER_DIR ?= /Library/Developer/CommandLineTools
endif
OPENMP ?= 0
GPU ?= 0
# 编译器相关默认标志 (命令行/环境可覆盖 FFLAGS; FC=nvfortran 时换用 NVHPC 选项)
IS_NVFC = $(findstring nvfortran,$(notdir $(FC)))
ifeq ($(IS_NVFC),)
    FFLAGS ?= -O2 -fPIC -Wall -Wextra -std=f2008 -ffree-line-length-none -cpp
else
    FFLAGS ?= -O2 -fPIC -Mpreprocess -Mfreeform
endif
ifeq ($(OPENMP),1)
    ifeq ($(IS_NVFC),)
        FFLAGS += -fopenmp
    else
        FFLAGS += -mp
    endif
endif
# GPU=1: OpenACC 卸载 + GPU 库后端 (fft_1d/fft_2d 经 mod_gpu_fft 走 cuFFT,
# sop_apply_3d 的设备路径经 mod_gpu_blas 走 cuBLAS); 与 OPENMP 互斥 (两套并行
# 指令不可同时启用), 无 GPU 时运行时回退主机
#   make GPU=1 FC=nvfortran -> -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS
#                              (真卸载; 守卫 _OPENACC && __PGI; 不带后两个标志时
#                               SOP 设备路径退回手写 OpenACC 点积内核, 慢但正确)
#   make GPU=1               -> gfortran -fopenacc (无 nvptx 卸载, 仅主机回退语义, cuFFT/cuBLAS 不编入)
ifeq ($(GPU),1)
    ifeq ($(IS_NVFC),)
        FFLAGS += -fopenacc
    else
        FFLAGS += -acc=gpu -cudalib=cufft -cudalib=cublas -DGM_HAVE_CUBLAS
    endif
endif
AR ?= ar
ARFLAGS ?= rcs

NJOBS ?= $(shell (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null) || echo 1)

SRC_DIR = src
TEST_DIR = tests
EX_DIR = examples
LIB_DIR = lib
MOD_DIR = include

# 全部模块源文件 (通配符, 与 src/ 自动同步; 编译顺序由 compile_modules.sh 依赖自愈)
MODULE_SRCS = $(wildcard $(SRC_DIR)/*.f90)

STATIC_LIB = $(SRC_DIR)/libgeneral_module.a

# 性能基准 (路线图「基准测试」项): 构建并运行核心核计时, 输出
# benchmarks/benchmark_results.json (规范化 JSON, §8.6/§8.8)
bench:
	@mkdir -p build_bench && cd build_bench && cmake $(CURDIR) -DCMAKE_BUILD_TYPE=Release \
	    -DENABLE_OPENMP=$(OPENMP) -DBUILD_EXAMPLES=OFF -DENABLE_PYTHON_TESTS=OFF > /dev/null \
	    && $(MAKE) -j4 GeneralModule_static > /dev/null \
	    && gfortran -O2 -ffree-line-length-none $(if $(filter 1,$(OPENMP)),-fopenmp,) \
	       -I include $(CURDIR)/benchmarks/bench_kernels.f90 lib/libgeneral_module.a -o bench_kernels \
	    && (mkdir -p $(CURDIR)/benchmarks && cd $(CURDIR) && ./build_bench/bench_kernels)
	@echo "==> benchmark JSON: benchmarks/benchmark_results.json"

.PHONY: all lib test test-python examples clean check help

all: lib

lib: $(STATIC_LIB)

$(STATIC_LIB): $(MODULE_SRCS) scripts/compile_modules.sh
	@echo "==> Building GeneralModule static library (parallel, up to $(NJOBS) jobs)..."
	@FFLAGS="$(FFLAGS)" bash scripts/compile_modules.sh $(SRC_DIR) "$(NJOBS)"
	@$(AR) $(ARFLAGS) $(STATIC_LIB) $(SRC_DIR)/*.o
	@echo "==> Library built: $(STATIC_LIB)"

# nvfortran 构建: 把编译器与标志透传给测试/示例脚本 (gfortran 构建沿用脚本内置默认)
SCRIPT_FC =
ifneq ($(IS_NVFC),)
SCRIPT_FC = GM_FC="$(FC)" GM_FFLAGS="$(FFLAGS)"
endif

test: lib
	@echo "==> Running full unit test suite..."
	@OPENMP=$(OPENMP) $(SCRIPT_FC) bash $(TEST_DIR)/run_all_tests.sh

test-python: ## Run pygenmod Python unit tests
	@echo "==> Running pygenmod Python unit tests..."
	@cd python && python3 test_pygenmod.py

examples: lib
	@echo "==> Building and running the physics examples..."
	@$(SCRIPT_FC) bash $(EX_DIR)/build_examples.sh

check: test
	@echo "==> Running Python tests..."
	@python3 python/test_pygenmod.py

clean:
	@echo "==> Cleaning build artifacts..."
	@rm -f $(SRC_DIR)/*.o $(SRC_DIR)/*.mod $(SRC_DIR)/*.a
	@rm -f $(TEST_DIR)/*.o $(TEST_DIR)/*.mod $(TEST_DIR)/*.dat
	@rm -f $(EX_DIR)/*.o $(EX_DIR)/*.mod $(EX_DIR)/*.dat
	@rm -f *.o *.mod *.a *.dylib *.so *.dat *.png
	@rm -rf build .fpm
	@echo "==> Clean complete."

help:
	@echo "Available targets in GeneralModule Makefile:"
	@echo "  make all      - Build the core static library (libgeneral_module.a)"
	@echo "  make test     - Run all unit test suites (bash tests/run_all_tests.sh)"
	@echo "  make examples - Build and execute all physics examples"
	@echo "  make check    - Run Fortran tests and Python pygenmod test suite"
	@echo "  make clean    - Remove all compiled objects, modules, and data outputs"
