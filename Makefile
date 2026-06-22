# sml-simplex build
#
#   make            build the test binary with MLton (default)
#   make test       build + run tests under MLton
#   make test-poly  run tests under Poly/ML (use-and-run; no link step)
#   make all-tests  run the suite under both compilers
#   make example    build + run examples/demo.sml (prints the LP report asset)
#   make clean      remove build artifacts
#
# Layout A (dependency-free): the solver in src/ is Standard ML Basis-library
# only.  No vendored deps, but the code is real-arithmetic heavy, so CI uses
# Variant B (Poly/ML 5.9.1 built from source).

MLTON      ?= mlton
POLY       ?= poly
BIN        := bin
TEST_MLB   := test/sources.mlb
SRCS       := $(wildcard src/* test/*.sml) $(TEST_MLB)

.PHONY: all test poly test-poly all-tests example clean

all: $(BIN)/test-mlton

example: $(BIN)/demo
	mkdir -p assets
	./$(BIN)/demo | tee assets/lp-report.txt

$(BIN)/demo: $(SRCS) examples/demo.sml examples/sources.mlb | $(BIN)
	$(MLTON) -output $@ examples/sources.mlb

$(BIN)/test-mlton: $(SRCS) | $(BIN)
	$(MLTON) -output $@ $(TEST_MLB)

test: $(BIN)/test-mlton
	$(BIN)/test-mlton

# Poly/ML has no native .mlb support; the suite runs at top level and exits on
# its own.  Load the simplex sources, then the harness/helpers, then each test
# suite and the driver, in dependency order.
poly test-poly:
	printf 'use "src/simplex.sig";\nuse "src/simplex.sml";\nuse "test/harness.sml";\nuse "test/support.sml";\nuse "test/test_lp.sml";\nuse "test/test_status.sml";\nuse "test/test_milp.sml";\nuse "test/entry.sml";\nuse "test/main.sml";\n' | $(POLY) -q --error-exit

all-tests: test test-poly

$(BIN):
	mkdir -p $(BIN)

clean:
	rm -f $(BIN)/test-mlton $(BIN)/demo
