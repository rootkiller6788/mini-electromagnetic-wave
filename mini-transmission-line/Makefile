# Makefile for mini-transmission-line
# Transmission Line Theory Module

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/transmission_line.c \
       src/tl_parameters.c \
       src/tl_impedance.c \
       src/tl_smith_chart.c \
       src/tl_s_parameters.c \
       src/tl_transient.c \
       src/tl_matching.c

OBJS = $(SRCS:.c=.o)

TEST_SRC = tests/test_transmission_line.c
TEST_BIN = tests/test_tl

EXAMPLES = examples/example_stub_matching \
           examples/example_tdr_fault \
           examples/example_s_parameter_cascade \
           examples/example_quarter_wave

.PHONY: all clean test examples

all: test examples

$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) -o $@ $(TEST_SRC) $(OBJS) $(LDFLAGS)

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c -o $@ $<

examples/example_stub_matching: $(OBJS) examples/example_stub_matching.c
	$(CC) $(CFLAGS) -o $@ examples/example_stub_matching.c $(OBJS) $(LDFLAGS)

examples/example_tdr_fault: $(OBJS) examples/example_tdr_fault.c
	$(CC) $(CFLAGS) -o $@ examples/example_tdr_fault.c $(OBJS) $(LDFLAGS)

examples/example_s_parameter_cascade: $(OBJS) examples/example_s_parameter_cascade.c
	$(CC) $(CFLAGS) -o $@ examples/example_s_parameter_cascade.c $(OBJS) $(LDFLAGS)

examples/example_quarter_wave: $(OBJS) examples/example_quarter_wave.c
	$(CC) $(CFLAGS) -o $@ examples/example_quarter_wave.c $(OBJS) $(LDFLAGS)

test: $(TEST_BIN)
	@echo "Running tests..."
	@$(TEST_BIN) || (echo "TESTS FAILED" && exit 1)
	@echo "All tests passed."

examples: $(EXAMPLES)

clean:
	rm -f src/*.o
	rm -f $(TEST_BIN)
	rm -f examples/example_stub_matching
	rm -f examples/example_tdr_fault
	rm -f examples/example_s_parameter_cascade
	rm -f examples/example_quarter_wave
