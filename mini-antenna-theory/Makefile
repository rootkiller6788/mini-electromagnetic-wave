CC := gcc
CFLAGS := -Wall -Wextra -std=c11 -O2 -g
LDFLAGS := -lm

INCDIR := include
SRCDIR := src
TESTDIR := tests
EXDIR := examples
BUILDDIR := build

INCLUDES := -I$(INCDIR)

LIB_SRCS := $(SRCDIR)/antenna_basics.c \
            $(SRCDIR)/antenna_math.c \
            $(SRCDIR)/antenna_radiation.c \
            $(SRCDIR)/antenna_arrays.c \
            $(SRCDIR)/antenna_canonical.c \
            $(SRCDIR)/antenna_impedance.c \
            $(SRCDIR)/antenna_numerical.c

LIB_OBJS := $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(LIB_SRCS))
LIB := $(BUILDDIR)/libantenna.a

TEST_SRCS := $(wildcard $(TESTDIR)/*.c)
TEST_BINS := $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/test_%,$(TEST_SRCS))

EX_SRCS := $(wildcard $(EXDIR)/*.c)
EX_BINS := $(patsubst $(EXDIR)/%.c,$(BUILDDIR)/ex_%,$(EX_SRCS))

.PHONY: all test clean

all: $(LIB) $(EX_BINS)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB): $(LIB_OBJS) | $(BUILDDIR)
	ar rcs $@ $^

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILDDIR) -lantenna $(LDFLAGS) -o $@

$(BUILDDIR)/ex_%: $(EXDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILDDIR) -lantenna $(LDFLAGS) -o $@

test: $(LIB) $(TEST_BINS)
	@echo "=== Running tests ==="
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "=== All tests passed ==="

clean:
	rm -rf $(BUILDDIR)
