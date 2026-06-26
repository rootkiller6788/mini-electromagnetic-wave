# Makefile for mini-microwave-circuit
# Microwave circuit theory: S-parameters, Smith chart, matching, filters, amplifiers

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -I./include
LDFLAGS  = -lm

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMDIR  = examples
BENCHDIR = benches
BUILDDIR = build

# Source files
SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Test files
TESTS    = $(wildcard $(TESTDIR)/*.c)
TESTBINS = $(TESTS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

# Example files
EXAMPLES = $(wildcard $(EXAMDIR)/*.c)
EXAMBINS = $(EXAMPLES:$(EXAMDIR)/%.c=$(BUILDDIR)/example_%)

# Library
LIBRARY  = $(BUILDDIR)/libmicrowave.a

.PHONY: all clean test examples lib

all: lib test examples

# Create build directory
$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# Build object files
$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Build static library
$(LIBRARY): $(OBJS) | $(BUILDDIR)
	ar rcs $@ $(OBJS)

lib: $(LIBRARY)

# Build test binaries
$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIBRARY) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lmicrowave $(LDFLAGS) -o $@

# Build example binaries
$(BUILDDIR)/example_%: $(EXAMDIR)/%.c $(LIBRARY) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lmicrowave $(LDFLAGS) -o $@

# Run all tests
test: $(TESTBINS)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TESTBINS); do \
		echo "--- Running $$t ---"; \
		if ./$$t; then passed=$$((passed+1)); \
		else failed=$$((failed+1)); fi; \
	done; \
	echo "=== Results: $$passed passed, $$failed failed ==="; \
	[ $$failed -eq 0 ] || exit 1

# Build all examples
examples: $(EXAMBINS)

# Run all examples
run-examples: examples
	@for e in $(EXAMBINS); do \
		echo "=== $$e ==="; ./$$e; \
	done

# Clean build artifacts
clean:
	rm -rf $(BUILDDIR)

# Line count
count:
	@echo "include/ lines:"
	@find include -name "*.h" -exec cat {} + | wc -l
	@echo "src/ lines (C + Lean):"
	@find src \( -name "*.c" -o -name "*.lean" \) -exec cat {} + | wc -l
	@echo "total include/ + src/:"
	@find . \( -path "*/include/*.h" -o -path "*/src/*.c" -o -path "*/src/*.lean" \) -exec cat {} + | wc -l

# Filler scan (SKILL.md §10.1)
audit:
	@echo "=== Filler Detection ==="
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . || echo "  _fnN: CLEAN"
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . || echo "  _auxN: CLEAN"
	@grep -rn "_ext[0-9]" --include="*.c" --include="*.h" . || echo "  _extN: CLEAN"
	@grep -rn "algorithm variant" --include="*.c" . || echo "  algorithm variant: CLEAN"
	@grep -rn "auxiliary function" --include="*.c" . || echo "  auxiliary function: CLEAN"
	@grep -rn "extension point" --include="*.c" . || echo "  extension point: CLEAN"
	@grep -rn "supplemental assert" --include="*.c" . || echo "  supplemental assert: CLEAN"
	@grep -rn "Module extension.*line" --include="*.c" . || echo "  Module extension line: CLEAN"
	@echo "=== Lean Filler Detection ==="
	@grep -rn "SystemMetric" --include="*.lean" . || echo "  SystemMetric: CLEAN"
	@grep -rn "traceability_matrix.*:=\s*\[\]" --include="*.lean" . || echo "  traceability_matrix:=[]: CLEAN"
	@grep -rn "by trivial" --include="*.lean" . || echo "  by trivial: CLEAN"
	@grep -rn "\bsorry\b" --include="*.lean" . || echo "  sorry: FOUND (documented in .lean)"
	@echo "=== Stub Detection ==="
	@find . -name "*.c" -size -200c -exec echo "SUSPECT: {}" \;
	@echo "=== Audit Complete ==="
