
SRC_DIR = src
BUILD_DIR = build
OUTPUT_DIR = output
DIRS = $(BUILD_DIR) $(OUTPUT_DIR) # List of directories that must exist

CXX = g++
FLAGS = -std=c++17 -O2 -Wall -Wextra -Wpedantic
FLAGS_OPEN_MP = -std=c++17 -O3 -fopenmp -Wall -Wextra -Wpedantic
INCLUDE = -I include -larmadillo

# Create directories if they do not exist
$(DIRS):
	mkdir -p $@

SRC_TEST = $(SRC_DIR)/tests.cpp $(SRC_DIR)/penning_trap.cpp
tests: $(DIRS) $(SRC_TEST)
	$(CXX) $(FLAGS) $(SRC_TEST) -o $(BUILD_DIR)/run_tests $(INCLUDE)

SRC_SINGLE_SIM = $(SRC_DIR)/single_particle_sim.cpp $(SRC_DIR)/penning_trap.cpp
single_particle_sim: $(DIRS) $(SRC_SINGLE_SIM)
	$(CXX) $(FLAGS) $(SRC_SINGLE_SIM) -o $(BUILD_DIR)/run_single_particle_sim $(INCLUDE)

SRC_TWO_SIM = $(SRC_DIR)/two_particle_sim.cpp $(SRC_DIR)/penning_trap.cpp
two_particle_sim: $(DIRS) $(SRC_TWO_SIM)
	$(CXX) $(FLAGS) $(SRC_TWO_SIM) -o $(BUILD_DIR)/run_two_particle_sim $(INCLUDE)

SRC_MANY_SIM = $(SRC_DIR)/many_particle_sim.cpp $(SRC_DIR)/penning_trap.cpp
many_particle_sim: $(DIRS) $(SRC_MANY_SIM)
	$(CXX) $(FLAGS_OPEN_MP) $(SRC_MANY_SIM) -o $(BUILD_DIR)/run_many_particle_sim $(INCLUDE)
