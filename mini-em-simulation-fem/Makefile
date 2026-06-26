# Makefile for mini-em-simulation-fem
# Finite Element Method for Electromagnetic Simulation

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build

SRCS = $(SRC_DIR)/fem_mesh.c \
       $(SRC_DIR)/fem_element.c \
       $(SRC_DIR)/fem_assembly.c \
       $(SRC_DIR)/fem_solver.c \
       $(SRC_DIR)/fem_boundary.c \
       $(SRC_DIR)/fem_postprocess.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)

TESTS = $(TST_DIR)/test_mesh \
        $(TST_DIR)/test_element \
        $(TST_DIR)/test_assembly \
        $(TST_DIR)/test_solver \
        $(TST_DIR)/test_postprocess

EXAMPLES = $(EXA_DIR)/ex_helmholtz_2d \
           $(EXA_DIR)/ex_cavity_eigenmodes \
           $(EXA_DIR)/ex_waveguide_2d

.PHONY: all test examples clean

all: $(OBJS)
	@echo "FEM simulation library built successfully."

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(TST_DIR)/test_mesh: $(TST_DIR)/test_mesh.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(TST_DIR)/test_element: $(TST_DIR)/test_element.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(TST_DIR)/test_assembly: $(TST_DIR)/test_assembly.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(TST_DIR)/test_solver: $(TST_DIR)/test_solver.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(TST_DIR)/test_postprocess: $(TST_DIR)/test_postprocess.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TESTS)
	@echo ""
	@echo "========================================="
	@echo " Running FEM Simulation Test Suite"
	@echo "========================================="
	@for t in $(TESTS); do echo ""; ./$$t || exit 1; done
	@echo ""
	@echo "========================================="
	@echo " All tests PASSED."
	@echo "========================================="

$(EXA_DIR)/ex_helmholtz_2d: $(EXA_DIR)/ex_helmholtz_2d.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(EXA_DIR)/ex_cavity_eigenmodes: $(EXA_DIR)/ex_cavity_eigenmodes.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

$(EXA_DIR)/ex_waveguide_2d: $(EXA_DIR)/ex_waveguide_2d.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "All examples built."
	@echo "Run: ./examples/ex_helmholtz_2d"

clean:
	rm -rf $(BLD_DIR)
	rm -f $(TESTS) $(EXAMPLES)
	@echo "Cleaned."
