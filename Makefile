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
FFLAGS ?= -O2 -fPIC -Wall -Wextra -std=f2008 -ffree-line-length-none -cpp
ifeq ($(OPENMP),1)
FFLAGS += -fopenmp
endif
# GPU=1: OpenACC 卸载路径 (sop_apply_3d / fft_1d 的热循环已双指令化);
# 与 OPENMP 互斥 (两套并行指令不可同时启用), 无 GPU 时运行时回退主机
ifeq ($(GPU),1)
FFLAGS += -fopenacc
endif
AR ?= ar
ARFLAGS ?= rcs

NJOBS ?= $(shell (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null) || echo 1)

SRC_DIR = src
TEST_DIR = tests
EX_DIR = examples
LIB_DIR = lib
MOD_DIR = include

# 52 核心模块源文件 (按拓扑依赖顺序排列)
MODULE_SRCS = \
	$(SRC_DIR)/mod_constants.f90 \
	$(SRC_DIR)/mod_special_functions.f90 \
	$(SRC_DIR)/mod_linear_algebra.f90 \
	$(SRC_DIR)/mod_dvr_grid.f90 \
	$(SRC_DIR)/mod_laser_pulse.f90 \
	$(SRC_DIR)/mod_absorbing_boundary.f90 \
	$(SRC_DIR)/mod_thermal_ensemble.f90 \
	$(SRC_DIR)/mod_wavepacket_propagator.f90 \
	$(SRC_DIR)/mod_coulomb_atomic.f90 \
	$(SRC_DIR)/mod_hhg_spectra.f90 \
	$(SRC_DIR)/mod_chebyshev_propagator.f90 \
	$(SRC_DIR)/mod_multistate_coupling.f90 \
	$(SRC_DIR)/mod_rovibrational.f90 \
	$(SRC_DIR)/mod_io_utils.f90 \
	$(SRC_DIR)/mod_interpolation.f90 \
	$(SRC_DIR)/mod_photofragment_flux.f90 \
	$(SRC_DIR)/mod_open_quantum.f90 \
	$(SRC_DIR)/mod_optimal_control.f90 \
	$(SRC_DIR)/mod_ti_scattering.f90 \
	$(SRC_DIR)/mod_td_scattering.f90 \
	$(SRC_DIR)/mod_field_scattering.f90 \
	$(SRC_DIR)/mod_dipolar_scattering.f90 \
	$(SRC_DIR)/mod_photoassociation.f90 \
	$(SRC_DIR)/mod_three_body_recombination.f90 \
	$(SRC_DIR)/mod_confined_scattering.f90 \
	$(SRC_DIR)/mod_autoionization_fano.f90 \
	$(SRC_DIR)/mod_crossed_field_scattering.f90 \
	$(SRC_DIR)/mod_triatomic_geometry.f90 \
	$(SRC_DIR)/mod_spinor_bec.f90 \
	$(SRC_DIR)/mod_hyperspherical_reactive.f90 \
	$(SRC_DIR)/mod_dipolar_droplets_lhy.f90 \
	$(SRC_DIR)/mod_strong_field_nsdi.f90 \
	$(SRC_DIR)/mod_feshbach_bound_states.f90 \
	$(SRC_DIR)/mod_attosecond_transient_absorption.f90 \
	$(SRC_DIR)/mod_bicircular_pecd.f90 \
	$(SRC_DIR)/mod_ultracold_reaction_shielding.f90 \
	$(SRC_DIR)/mod_rydberg_blockade.f90 \
	$(SRC_DIR)/mod_surface_scattering.f90 \
	$(SRC_DIR)/mod_surface_reaction_er.f90 \
	$(SRC_DIR)/mod_surface_electronic_friction.f90 \
	$(SRC_DIR)/mod_grazing_fast_atom_diffraction.f90 \
	$(SRC_DIR)/mod_ion_atom_scattering.f90 \
	$(SRC_DIR)/mod_surface_hopping_fssh.f90 \
	$(SRC_DIR)/mod_molecular_alignment.f90 \
	$(SRC_DIR)/mod_optical_lattice_hubbard.f90 \
	$(SRC_DIR)/mod_reaction_path_hamiltonian.f90 \
	$(SRC_DIR)/mod_relativistic_atomic.f90 \
	$(SRC_DIR)/mod_resonant_xray_scattering.f90 \
	$(SRC_DIR)/mod_penning_associative_ionization.f90 \
	$(SRC_DIR)/mod_coulomb_threebody.f90 \
	$(SRC_DIR)/mod_qct_dynamics.f90 \
	$(SRC_DIR)/mod_sop_hamiltonian.f90 \
	$(SRC_DIR)/mod_tensor_train.f90 \
	$(SRC_DIR)/mod_sparse_grid.f90 \
	$(SRC_DIR)/mod_watson_rotor.f90 \
	$(SRC_DIR)/mod_polyatomic_vib.f90 \
	$(SRC_DIR)/general_module.f90

MODULE_OBJS = $(MODULE_SRCS:.f90=.o)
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

test: lib
	@echo "==> Running full unit test suite (59 test suites)..."
	@OPENMP=$(OPENMP) bash $(TEST_DIR)/run_all_tests.sh

test-python: ## Run pygenmod Python unit tests (28 tests)
	@echo "==> Running pygenmod Python unit tests..."
	@cd python && python3 test_pygenmod.py

examples: lib
	@echo "==> Building and running physical examples (36 examples)..."
	@bash $(EX_DIR)/build_examples.sh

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
	@echo "  make test     - Run all 59 unit test suites (593 assertions)"
	@echo "  make examples - Build and execute all 35 physics examples"
	@echo "  make check    - Run Fortran tests and Python pygenmod test suite"
	@echo "  make clean    - Remove all compiled objects, modules, and data outputs"
