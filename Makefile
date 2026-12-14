ifeq ($(origin CXX), default)
CXX := clang++
endif
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra
SAN_CXXFLAGS := -std=c++17 -O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer
BUILD_DIR := build
SAN_DIR := $(BUILD_DIR)/san

TARGETS := \
	$(BUILD_DIR)/advection_profile \
	$(BUILD_DIR)/advection_convergence \
	$(BUILD_DIR)/nozzle_euler_1d \
	$(BUILD_DIR)/heat_2d_lod \
	$(BUILD_DIR)/poisson_2d_iterative

SAN_TARGETS := \
	$(SAN_DIR)/advection_profile \
	$(SAN_DIR)/advection_convergence \
	$(SAN_DIR)/nozzle_euler_1d \
	$(SAN_DIR)/heat_2d_lod \
	$(SAN_DIR)/poisson_2d_iterative

.PHONY: all sanitize test test-sanitize clean

all: $(TARGETS)

sanitize: $(SAN_TARGETS)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(SAN_DIR):
	mkdir -p $(SAN_DIR)

$(BUILD_DIR)/advection_profile: \
	01_advection_1d/solve_profile.cpp \
	01_advection_1d/advection_solver.cpp \
	01_advection_1d/advection_solver.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) 01_advection_1d/solve_profile.cpp 01_advection_1d/advection_solver.cpp -o $@

$(BUILD_DIR)/advection_convergence: \
	01_advection_1d/convergence_study.cpp \
	01_advection_1d/advection_solver.cpp \
	01_advection_1d/advection_solver.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) 01_advection_1d/convergence_study.cpp 01_advection_1d/advection_solver.cpp -o $@

$(BUILD_DIR)/nozzle_euler_1d: \
	02_nozzle_euler_1d/main.cpp \
	02_nozzle_euler_1d/nozzle_solvers.cpp \
	02_nozzle_euler_1d/nozzle_solvers.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) 02_nozzle_euler_1d/main.cpp 02_nozzle_euler_1d/nozzle_solvers.cpp -o $@

$(BUILD_DIR)/heat_2d_lod: \
	03_heat_2d_lod/main.cpp \
	03_heat_2d_lod/heat_solver.cpp \
	03_heat_2d_lod/calc_grid.cpp \
	03_heat_2d_lod/heat_solver.hpp \
	03_heat_2d_lod/calc_grid.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) 03_heat_2d_lod/main.cpp 03_heat_2d_lod/heat_solver.cpp 03_heat_2d_lod/calc_grid.cpp -o $@

$(BUILD_DIR)/poisson_2d_iterative: \
	04_poisson_2d_iterative/main.cpp \
	04_poisson_2d_iterative/poisson_solvers.cpp \
	04_poisson_2d_iterative/calc_grid.cpp \
	04_poisson_2d_iterative/poisson_solvers.hpp \
	04_poisson_2d_iterative/calc_grid.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) 04_poisson_2d_iterative/main.cpp 04_poisson_2d_iterative/poisson_solvers.cpp 04_poisson_2d_iterative/calc_grid.cpp -o $@

$(SAN_DIR)/advection_profile: \
	01_advection_1d/solve_profile.cpp \
	01_advection_1d/advection_solver.cpp \
	01_advection_1d/advection_solver.hpp | $(SAN_DIR)
	$(CXX) $(SAN_CXXFLAGS) 01_advection_1d/solve_profile.cpp 01_advection_1d/advection_solver.cpp -o $@

$(SAN_DIR)/advection_convergence: \
	01_advection_1d/convergence_study.cpp \
	01_advection_1d/advection_solver.cpp \
	01_advection_1d/advection_solver.hpp | $(SAN_DIR)
	$(CXX) $(SAN_CXXFLAGS) 01_advection_1d/convergence_study.cpp 01_advection_1d/advection_solver.cpp -o $@

$(SAN_DIR)/nozzle_euler_1d: \
	02_nozzle_euler_1d/main.cpp \
	02_nozzle_euler_1d/nozzle_solvers.cpp \
	02_nozzle_euler_1d/nozzle_solvers.hpp | $(SAN_DIR)
	$(CXX) $(SAN_CXXFLAGS) 02_nozzle_euler_1d/main.cpp 02_nozzle_euler_1d/nozzle_solvers.cpp -o $@

$(SAN_DIR)/heat_2d_lod: \
	03_heat_2d_lod/main.cpp \
	03_heat_2d_lod/heat_solver.cpp \
	03_heat_2d_lod/calc_grid.cpp \
	03_heat_2d_lod/heat_solver.hpp \
	03_heat_2d_lod/calc_grid.hpp | $(SAN_DIR)
	$(CXX) $(SAN_CXXFLAGS) 03_heat_2d_lod/main.cpp 03_heat_2d_lod/heat_solver.cpp 03_heat_2d_lod/calc_grid.cpp -o $@

$(SAN_DIR)/poisson_2d_iterative: \
	04_poisson_2d_iterative/main.cpp \
	04_poisson_2d_iterative/poisson_solvers.cpp \
	04_poisson_2d_iterative/calc_grid.cpp \
	04_poisson_2d_iterative/poisson_solvers.hpp \
	04_poisson_2d_iterative/calc_grid.hpp | $(SAN_DIR)
	$(CXX) $(SAN_CXXFLAGS) 04_poisson_2d_iterative/main.cpp 04_poisson_2d_iterative/poisson_solvers.cpp 04_poisson_2d_iterative/calc_grid.cpp -o $@

define RUN_SMOKE_TESTS
	@set -eu; \
	BIN_DIR="$$(cd $(1) && pwd)"; \
	TMP_DIR="$$(mktemp -d)"; \
	trap 'rm -rf "$$TMP_DIR"' EXIT; \
	cd "$$TMP_DIR"; \
	echo "[test] 01_advection_1d (N=40, M=400)"; \
	"$$BIN_DIR/advection_profile" 40 400; \
	test "$$(wc -l < Solution.txt | tr -d ' ')" -eq 41; \
	echo "[test] 02_nozzle_euler_1d (2 refinement levels: N=16, 64)"; \
	"$$BIN_DIR/nozzle_euler_1d" 2 >/dev/null; \
	test "$$(wc -l < output/Error.txt | tr -d ' ')" -eq 2; \
	echo "[test] 03_heat_2d_lod (mode 2: P=40, N=10, M=10)"; \
	"$$BIN_DIR/heat_2d_lod" 2 40 10 10; \
	test "$$(wc -l < Error_40_10_10.txt | tr -d ' ')" -eq 10; \
	echo "[test] 04_poisson_2d_iterative (default benchmark: N=M=32)"; \
	"$$BIN_DIR/poisson_2d_iterative" | grep -q "Gauss-Seidel 9-point method"; \
	echo "[test] All smoke checks passed ($(1))."
endef

test: all
	$(call RUN_SMOKE_TESTS,$(BUILD_DIR))

test-sanitize: sanitize
	$(call RUN_SMOKE_TESTS,$(SAN_DIR))

clean:
	rm -rf $(BUILD_DIR)
