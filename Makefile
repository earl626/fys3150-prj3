
SRC_DIR = src
BUILD_DIR = build
OUTPUT_DIR = output
DIRS = $(BUILD_DIR) $(OUTPUT_DIR) # List of directories that must exist

CXX = g++
TARGET = $(BUILD_DIR)/main
SRC = main.cpp $(SRC_DIR)/penning_trap.cpp $(SRC_DIR)/tests.cpp
FLAGS = -std=c++17 -O2 -Wall -Wextra -Wpedantic
INCLUDE = -I include -larmadillo

all: $(DIRS) $(TARGET)

# Create directories if they do not exist
$(DIRS):
	mkdir -p $@

$(TARGET): $(DIRS) $(SRC)
	$(CXX) $(FLAGS) $(SRC) -o $@ $(INCLUDE)
