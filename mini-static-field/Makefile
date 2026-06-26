# Makefile — mini-static-field
# Builds library, tests, and examples for static electromagnetic field analysis.

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm

# Source files for the library
LIB_SRCS = src/field_types.c \
           src/electrostatics.c \
           src/magnetostatics.c \
           src/multipole.c \
           src/boundary_value.c \
           src/numerical_methods.c \
           src/green_functions.c

LIB_OBJS = $(LIB_SRCS:.c=.o)

# Test
TEST_SRC   = tests/test_static_field.c
TEST_BIN   = tests/test_static_field

# Examples
EX_SRC1 = examples/capacitor_analysis.c
EX_SRC2 = examples/coaxial_cable.c
EX_SRC3 = examples/solenoid_field.c
EX_BIN1 = examples/capacitor_analysis
EX_BIN2 = examples/coaxial_cable
EX_BIN3 = examples/solenoid_field

.PHONY: all clean test examples run-examples

all: test examples

# ─── Library objects ───

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# ─── Test ───

$(TEST_BIN): $(TEST_SRC) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

# ─── Examples ───

$(EX_BIN1): $(EX_SRC1) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN2): $(EX_SRC2) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN3): $(EX_SRC3) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

examples: $(EX_BIN1) $(EX_BIN2) $(EX_BIN3)

# ─── Run examples ───

run-examples:
	./$(EX_BIN1)
	@echo ""
	./$(EX_BIN2)
	@echo ""
	./$(EX_BIN3)

# ─── Clean ───

clean:
	rm -f src/*.o
	rm -f $(TEST_BIN).exe $(TEST_BIN)
	rm -f $(EX_BIN1).exe $(EX_BIN1)
	rm -f $(EX_BIN2).exe $(EX_BIN2)
	rm -f $(EX_BIN3).exe $(EX_BIN3)
