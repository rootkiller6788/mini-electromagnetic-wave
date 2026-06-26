# Makefile for mini-plane-wave
# Uniform Plane Wave Theory — Reflection, Transmission, Polarization, Propagation
#
# Targets:
#   make all       — build library and all binaries
#   make test      — build and run all tests
#   make examples  — build all examples
#   make clean     — remove build artifacts
#   make lines     — count lines in include/ + src/

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
CFLAGS  += -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build

# Source files
SRCS     = $(wildcard $(SRC_DIR)/*.c)
OBJS     = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)

# Test files (excluding src)
TEST_SRCS = $(wildcard $(TST_DIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TST_DIR)/%.c=$(BLD_DIR)/%)

# Example files
EXA_SRCS  = $(wildcard $(EXA_DIR)/*.c)
EXA_BINS  = $(EXA_SRCS:$(EXA_DIR)/%.c=$(BLD_DIR)/ex_%)

.PHONY: all test examples clean lines check

all: $(TEST_BINS) $(EXA_BINS)

# Build directory
$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# Compile object files
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Link test binaries
$(BLD_DIR)/%: $(TST_DIR)/%.c $(OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

# Link example binaries
$(BLD_DIR)/ex_%: $(EXA_DIR)/%.c $(OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

# Run all tests
test: $(TEST_BINS)
	@echo "=== Running All Tests ==="
	@failed=0; \
	for t in $(TEST_BINS); do \
		echo ""; \
		echo "--- $$t ---"; \
		./$$t || failed=$$(($$failed+1)); \
	done; \
	echo ""; \
	echo "=== Test Summary: $$failed failures ==="; \
	exit $$failed

# Build examples
examples: $(EXA_BINS)
	@echo "=== Examples Built ==="
	@for e in $(EXA_BINS); do echo "  $$e"; done

# Count lines
lines:
	@echo "include/ lines:"
	@find $(INC_DIR) -name "*.h" -exec cat {} + | wc -l
	@echo "src/ lines (C):"
	@find $(SRC_DIR) -name "*.c" -exec cat {} + | wc -l
	@echo "src/ lines (Lean):"
	@find $(SRC_DIR) -name "*.lean" -exec cat {} + | wc -l 2>/dev/null || echo "0"
	@echo "---"
	@echo "include/ + src/*.c total:"
	@bash -c 'cat $(INC_DIR)/*.h $(SRC_DIR)/*.c | wc -l'

# Filler detection
check:
	@echo "=== Filler Detection ==="
	@grep -rn "_fn[0-9]" $(SRC_DIR)/ $(TST_DIR)/ $(EXA_DIR)/ 2>/dev/null || echo "  No _fnN patterns found"
	@grep -rn "_aux[0-9]" $(SRC_DIR)/ $(TST_DIR)/ $(EXA_DIR)/ 2>/dev/null || echo "  No _auxN patterns found"
	@grep -rn "_ext[0-9][^a-z]" $(SRC_DIR)/ $(TST_DIR)/ $(EXA_DIR)/ 2>/dev/null || echo "  No _extN patterns found"
	@grep -rn "algorithm variant" $(SRC_DIR)/ 2>/dev/null || echo "  No 'algorithm variant' found"
	@grep -rn "\bsorry\b" $(SRC_DIR)/*.lean 2>/dev/null || echo "  No 'sorry' in Lean files"
	@grep -rn "TODO\|FIXME\|placeholder\|stub" $(SRC_DIR)/ $(INC_DIR)/ 2>/dev/null || echo "  No TODO/FIXME/placeholder/stub found"

clean:
	rm -rf $(BLD_DIR)
