# Makefile -- Green Computing project (M2 CHPS)
#
#   make            build the library objects and the test programs (release flags)
#   make test       build and run every unit test
#   make bench      run the timing benchmark of the matrix product
#   make debug      rebuild the tests with AddressSanitizer + UBSan and run them
#   make clean      remove build/ (never touches data/ or results/)
#
# Flags: -O2 without -ffast-math (IEEE semantics preserved: the numerical
# errors measured in the experiments must not come from unsafe optimisations),
# no -march=native (portable, reproducible binaries).

CC      ?= gcc
CSTD    := -std=c11
WARN    := -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion
OPT     ?= -O2 -g
SZ3DIR  := third_party/install
CFLAGS  := $(CSTD) $(WARN) $(OPT) -Iinclude -I$(SZ3DIR)/include
# zfp: system library (libzfp-dev 1.0.1); SZ3: built locally in third_party/,
# found at run time through an rpath relative to the binary (path has a space).
LIBS    := -lzfp -L$(SZ3DIR)/lib -lSZ3c -Wl,-rpath,'$$ORIGIN/../$(SZ3DIR)/lib' -lm
SANLD   ?=
LDLIBS  := $(LIBS) $(SANLD)

BUILD   := build
SRC     := src/matrix.c src/multiplication.c src/gauss.c src/cholesky.c src/sdrbench.c src/codec.c src/measurement.c src/validation.c
OBJ     := $(SRC:src/%.c=$(BUILD)/%.o)

TESTS   := $(BUILD)/test_matrix $(BUILD)/test_gauss $(BUILD)/test_cholesky $(BUILD)/test_codec
BENCH   := $(BUILD)/bench_multiplication
GCBENCH := $(BUILD)/gcbench

.PHONY: all test bench debug clean

all: $(TESTS) $(BENCH) $(GCBENCH)

$(GCBENCH): src/gcbench.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDLIBS) -o $@

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/%.o: src/%.c $(wildcard include/*.h) | $(BUILD)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD)/test_%: tests/test_%.c tests/test_common.h $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDLIBS) -o $@

$(BUILD)/bench_%: tests/bench_%.c tests/test_common.h $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDLIBS) -o $@

test: $(TESTS)
	@set -e; for t in $(TESTS); do ./$$t; done

bench: $(BENCH)
	./$(BENCH) 10

debug:
	$(MAKE) clean
	$(MAKE) test OPT="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer" \
	             SANLD="-fsanitize=address,undefined"
	$(MAKE) clean

clean:
	rm -rf $(BUILD)
