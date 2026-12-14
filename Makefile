ifeq ($(origin CXX), default)
CXX := clang++
endif
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra
BUILD_DIR := build

TARGETS := \
	$(BUILD_DIR)/advection_profile \
	$(BUILD_DIR)/advection_convergence \
	$(BUILD_DIR)/nozzle_euler_1d \
	$(BUILD_DIR)/heat_2d_lod \
	$(BUILD_DIR)/poisson_2d_iterative

.PHONY: all clean

all: $(TARGETS)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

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

clean:
	rm -rf $(BUILD_DIR)
