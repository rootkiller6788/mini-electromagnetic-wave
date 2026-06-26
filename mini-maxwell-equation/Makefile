# Makefile -- mini-maxwell-equation
# Maxwell's Equations: EM field theory, wave propagation, numerical solvers
#
# Targets:
#   make          -- build library and tests
#   make test     -- run test suite
#   make examples -- build all examples
#   make all      -- build everything
#   make clean    -- remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EX_DIR   = examples
DM_DIR   = demos
BN_DIR   = benches
BLD_DIR  = build

SRCS = $(SRC_DIR)/maxwell_field.c        $(SRC_DIR)/maxwell_wave.c        $(SRC_DIR)/maxwell_solver.c        $(SRC_DIR)/maxwell_sources.c        $(SRC_DIR)/maxwell_analytical.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
LIB = $(BLD_DIR)/libmaxwell.a
TEST_SRC = $(TST_DIR)/test_maxwell.c
TEST_BIN = $(BLD_DIR)/test_maxwell

EX1_SRC = $(EX_DIR)/ex1_plane_wave.c
EX2_SRC = $(EX_DIR)/ex2_waveguide.c
EX3_SRC = $(EX_DIR)/ex3_antenna.c
EX1_BIN = $(BLD_DIR)/ex1_plane_wave
EX2_BIN = $(BLD_DIR)/ex2_waveguide
EX3_BIN = $(BLD_DIR)/ex3_antenna

DEMO_SRC = $(DM_DIR)/demo_em_wave.c
DEMO_BIN = $(BLD_DIR)/demo_em_wave
BENCH_SRC = $(BN_DIR)/bench_maxwell.c
BENCH_BIN = $(BLD_DIR)/bench_maxwell

.PHONY: all test examples demo bench clean

all: $(LIB) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(DEMO_BIN) $(BENCH_BIN)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(LIB): $(BLD_DIR) $(OBJS)
	ar rcs $@ $(OBJS)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TEST_BIN): $(LIB) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

$(EX1_BIN): $(LIB) $(EX1_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX1_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

$(EX2_BIN): $(LIB) $(EX2_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX2_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

$(EX3_BIN): $(LIB) $(EX3_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX3_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

$(DEMO_BIN): $(LIB) $(DEMO_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(DEMO_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

$(BENCH_BIN): $(LIB) $(BENCH_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(BENCH_SRC) -L$(BLD_DIR) -lmaxwell $(LDFLAGS) -o $@

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

demo: $(DEMO_BIN)

bench: $(BENCH_BIN)

clean:
	rm -rf $(BLD_DIR)
