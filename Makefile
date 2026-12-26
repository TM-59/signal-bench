CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/sampling.c
HEADERS := src/sampling.h

.PHONY: all test check clean theory-figs theory-check
all: test_sampling theory_figs

test_sampling: $(MODEL) tests/test_sampling.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_sampling.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_sampling
	./test_sampling

# Regenerates the figures of docs/theory and docs/theory/figures/values.md.
theory_figs: $(MODEL) src/svg.c tests/theory_figs.c $(HEADERS) src/svg.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) src/svg.c tests/theory_figs.c $(LDLIBS)

theory-figs: theory_figs
	mkdir -p docs/theory/figures
	./theory_figs docs/theory/figures

# Fails when a statement has no figure, a figure or link is broken, a function or test named in
# docs/theory is gone, or a public function is undocumented.
theory-check:
	$(PYTHON) scripts/theory_check.py

# Build, tests and the theory handbook check.
check: all test theory-check

clean:
	rm -f test_sampling theory_figs
