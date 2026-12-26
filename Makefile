CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/sampling.c
HEADERS := src/sampling.h

.PHONY: all test check clean
all: test_sampling

test_sampling: $(MODEL) tests/test_sampling.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_sampling.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_sampling
	./test_sampling

# Build and tests.
check: all test

clean:
	rm -f test_sampling theory_figs
