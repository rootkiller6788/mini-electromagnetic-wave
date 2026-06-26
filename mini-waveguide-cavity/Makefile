# Makefile — mini-waveguide-cavity
# Waveguide and Cavity Resonator Theory
# Rectangular/Circular Waveguides, Cavity Resonators, Coupling, S-Parameters
#
# Targets:
#   make          — build library and tests
#   make test     — run test suite
#   make examples — build all examples
#   make all      — build everything
#   make clean    — remove build artifacts
#
# References:
#   Pozar "Microwave Engineering" §3, §6, §7
#   Ulaby & Ravaioli "Fundamentals of Applied Electromagnetics" §8-9
#   Collin "Foundations for Microwave Engineering" §3-7
#   Montgomery et al. "Principles of Microwave Circuits" (Rad Lab vol. 8)
#
# MIT 6.630 · Stanford EE247 · Berkeley EE117 · ETH 227-0455

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EX_DIR   = examples
BLD_DIR  = build

# Source files
SRCS = $(SRC_DIR)/waveguide_core.c \
       $(SRC_DIR)/waveguide_rectangular.c \
       $(SRC_DIR)/waveguide_circular.c \
       $(SRC_DIR)/waveguide_cavity.c \
       $(SRC_DIR)/waveguide_analysis.c \
       $(SRC_DIR)/waveguide_coupling.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)

# Library
LIB = $(BLD_DIR)/libwaveguide.a

# Tests
TEST_SRC = $(TST_DIR)/test_waveguide_cavity.c
TEST_BIN = $(BLD_DIR)/test_waveguide_cavity

# Examples
EX1_SRC = $(EX_DIR)/ex1_waveguide_band_design.c
EX2_SRC = $(EX_DIR)/ex2_cavity_filter_design.c
EX3_SRC = $(EX_DIR)/ex3_material_measurement.c
EX1_BIN = $(BLD_DIR)/ex1_waveguide_band_design
EX2_BIN = $(BLD_DIR)/ex2_cavity_filter_design
EX3_BIN = $(BLD_DIR)/ex3_material_measurement

.PHONY: all test examples clean

all: $(LIB) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

# Build directory
$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# Library
$(LIB): $(BLD_DIR) $(OBJS)
	ar rcs $@ $(OBJS)

# Compile source files
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Test binary
$(TEST_BIN): $(LIB) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) -L$(BLD_DIR) -lwaveguide $(LDFLAGS) -o $@

# Example binaries
$(EX1_BIN): $(LIB) $(EX1_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX1_SRC) -L$(BLD_DIR) -lwaveguide $(LDFLAGS) -o $@

$(EX2_BIN): $(LIB) $(EX2_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX2_SRC) -L$(BLD_DIR) -lwaveguide $(LDFLAGS) -o $@

$(EX3_BIN): $(LIB) $(EX3_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX3_SRC) -L$(BLD_DIR) -lwaveguide $(LDFLAGS) -o $@

# Run test
test: $(TEST_BIN)
	./$(TEST_BIN)

# Build examples
examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

# Clean
clean:
	rm -rf $(BLD_DIR)
