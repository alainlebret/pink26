CC ?= cc
AR ?= ar

WARN   = -std=c11 -Wall -Wextra -Wpedantic -Wformat=2 -Werror
DEFS   = -DMC_64_BITS -DUNIXIO -DPC
INCS   = -Iinclude -Isrc/include -Isrc/legacy/include
CFLAGS_BASE = $(WARN) $(INCS) $(DEFS)
CFLAGS  = $(CFLAGS_BASE) -O2
# Strict -std=c11 hides clock_gettime(), which minunit uses for its timers.
TEST_DEFS = -D_POSIX_C_SOURCE=200809L
TEST_HEADERS = tests/include/minunit.h tests/include/p26_test_helpers.h tests/include/reference_topology.h tests/include/p26_topology_signature.h tests/include/p26_test_shapes.h tests/include/p26_gray_topology.h
# Independent reference implementations, linked into the tests that compare against them.
TEST_SUPPORT = $(wildcard tests/support/*.c)
ASAN_CFLAGS = $(CFLAGS_BASE) -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer -g -O1

# Files of src/legacy/ written by pink26. Every other src/legacy/*.c is an admitted
# Pink file. Same list as P26_OWNED_LEGACY_SOURCES in CMakeLists.txt: edit both.
OWNED_LEGACY = xv.c legacy_guard.c topology.c mcimage_shim.c distance.c skeleton.c parallel_skeleton.c framing.c grayscale.c watershed.c point_selection.c
OWNED_LEGACY_FILES = $(addprefix src/legacy/,$(OWNED_LEGACY))

# Admitted Pink files: Pink's assert(!is_on_frame(...)) vanishes under NDEBUG,
# leaving unused parameters/functions. Same policy as CMakeLists.txt.
PINK_FLAGS = -Wno-unused-parameter -Wno-unused-function
pink_flags = $(if $(filter src/legacy/%,$(1)),$(if $(filter $(1),$(OWNED_LEGACY_FILES)),,$(PINK_FLAGS)))

SRCS  = $(wildcard src/core/*.c src/ops/*.c src/legacy/*.c)
TESTS = $(wildcard tests/c/test_*.c)

OBJS      = $(patsubst src/%.c,build/obj/%.o,$(SRCS))
ASAN_OBJS = $(patsubst src/%.c,build-asan/obj/%.o,$(SRCS))
TEST_BINS      = $(patsubst tests/c/%.c,build/tests/%,$(TESTS))
ASAN_TEST_BINS = $(patsubst tests/c/%.c,build-asan/tests/%,$(TESTS))

.PHONY: all test asan check-release oracle check-oracle-prefix exhaustive fuzz format format-check check-encoding docs clean

all: build/libpink26.a

build/libpink26.a: $(OBJS)
	@mkdir -p $(@D)
	$(AR) rcs $@ $^

build/obj/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(call pink_flags,$<) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

build-asan/libpink26.a: $(ASAN_OBJS)
	@mkdir -p $(@D)
	$(AR) rcs $@ $^

build-asan/obj/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(ASAN_CFLAGS) $(call pink_flags,$<) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

build/tests/%: tests/c/%.c $(TEST_SUPPORT) build/libpink26.a $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(TEST_DEFS) -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/libpink26.a -pthread -lm -o $@

build-asan/tests/%: tests/c/%.c $(TEST_SUPPORT) build-asan/libpink26.a $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(ASAN_CFLAGS) $(TEST_DEFS) -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build-asan/libpink26.a -pthread -lm -o $@

# Release-flag gate: every library source with the strict warnings at -O3 -DNDEBUG,
# as the CMake Release build compiles it (asserts vanish, which Makefile -O2 builds hide).
# -U then -D: some toolchains (Ubuntu gcc) already define _FORTIFY_SOURCE; the hardened
# checks need optimisation and catch warnings that plain builds hide.
RELEASE_CFLAGS = $(CFLAGS_BASE) -O3 -DNDEBUG -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=3
RELEASE_OBJS   = $(patsubst src/%.c,build-release/obj/%.o,$(SRCS))

build-release/obj/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(RELEASE_CFLAGS) $(call pink_flags,$<) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

check-release: $(RELEASE_OBJS)

test: check-encoding $(TEST_BINS)
	@set -e; for t in $(TEST_BINS); do echo "== $$t"; ./$$t; done

# LSan suppressions: accepted leaks on internal aborts (see tests/lsan.supp).
asan: export LSAN_OPTIONS = suppressions=$(CURDIR)/tests/lsan.supp:print_suppressions=0
asan: $(ASAN_TEST_BINS)
	@set -e; for t in $(ASAN_TEST_BINS); do echo "== $$t"; ./$$t; done

# Exhaustive 3D check (2^26 neighborhoods x 2 connectivities) against the
# independent reference. Separate binary, at -O2 whatever CFLAGS says.
# Optional argument: make exhaustive EXHAUSTIVE_ARGS=1 runs on one thread.
EXHAUSTIVE_ARGS ?=
# sysconf(_SC_NPROCESSORS_ONLN) is outside strict POSIX (glibc and macOS ask for these).
EXHAUSTIVE_DEFS = -D_DEFAULT_SOURCE -D_DARWIN_C_SOURCE

build/exhaustive_3d: tests/exhaustive/exhaustive_3d.c $(TEST_SUPPORT) build/libpink26.a tests/include/reference_topology.h
	@mkdir -p $(@D)
	$(CC) $(CFLAGS_BASE) -O2 $(TEST_DEFS) $(EXHAUSTIVE_DEFS) -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/libpink26.a -pthread -lm -o $@

# Topology of the 3D parallel thinnings on all 2x2x2 blocks and 20000 random 3x3x3 windows.
build/test_parallel_cliques_3d: tests/exhaustive/test_parallel_cliques_3d.c $(TEST_SUPPORT) build/libpink26.a $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS_BASE) -O2 $(TEST_DEFS) -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/libpink26.a -pthread -lm -o $@

# test_parallel_skeleton with the 50 images of the 3D symmetry test (10 in make test).
build/test_parallel_skeleton_full: tests/c/test_parallel_skeleton.c $(TEST_SUPPORT) build/libpink26.a $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS_BASE) -O2 $(TEST_DEFS) -DP26_SYMMETRY_IMAGES_3D=50 -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/libpink26.a -pthread -lm -o $@

# Mask-free reference of the 3D critical kernels ([BC14] definitions only), written during review.
build/test_critical_kernel_reference_3d: tests/exhaustive/test_critical_kernel_reference_3d.c $(TEST_SUPPORT) build/libpink26.a $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS_BASE) -O2 $(TEST_DEFS) $(EXHAUSTIVE_DEFS) -Itests/include -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/libpink26.a -pthread -lm -o $@

exhaustive: build/exhaustive_3d build/test_parallel_cliques_3d build/test_parallel_skeleton_full build/test_critical_kernel_reference_3d
	./build/test_parallel_cliques_3d
	./build/test_critical_kernel_reference_3d
	./build/test_parallel_skeleton_full
	./build/exhaustive_3d $(EXHAUSTIVE_ARGS)

# Oracle: frozen Pink sources, compiled for tests only (never shipped).
# Isolation: no -Isrc/include or -Isrc/legacy/include (xv.h and the legacy
# headers define struct xvimage, as does pink_ref).
ORACLE_DIR   = tests/oracle/pink_ref
ORACLE_BASE_CFLAGS = -std=gnu99 -w -O1 $(DEFS) -I$(ORACLE_DIR)/include
# Every external symbol of the frozen copy is renamed pinkref_<name> by the generated
# header, so a binary can link it together with libpink26.a (same names, admitted code).
ORACLE_PREFIX = tests/oracle/pinkref_prefix.h
ORACLE_CFLAGS = $(ORACLE_BASE_CFLAGS) -include $(ORACLE_PREFIX)
# -Wno-strict-prototypes: the vendored mctopo3d.h declares init_topo3d() without a prototype.
ORACLE_TEST_CFLAGS = $(WARN) -Wno-strict-prototypes $(DEFS) -I$(ORACLE_DIR)/include -Itests/oracle -Iinclude -Itests/include $(TEST_DEFS) -O1
ORACLE_SRCS  = $(wildcard $(ORACLE_DIR)/src/lib/*.c)
# Stand-ins for Pink functions the frozen copy calls but does not vendor (see the file).
ORACLE_STUBS = tests/oracle/pinkref_stubs.c
ORACLE_OBJS  = $(patsubst $(ORACLE_DIR)/src/lib/%.c,build/oracle/obj/%.o,$(ORACLE_SRCS)) build/oracle/stubs/pinkref_stubs.o
ORACLE_TESTS = $(wildcard tests/oracle/test_oracle_*.c)
ORACLE_BINS  = $(patsubst tests/oracle/%.c,build/oracle/%,$(ORACLE_TESTS))

build/oracle/libpinkref.a: $(ORACLE_OBJS)
	@mkdir -p $(@D)
	$(AR) rcs $@ $^

build/oracle/obj/%.o: $(ORACLE_DIR)/src/lib/%.c $(ORACLE_PREFIX)
	@mkdir -p $(@D)
	$(CC) $(ORACLE_CFLAGS) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

# Our code, with the warnings of the oracle tests; renamed by the prefix header too.
build/oracle/stubs/pinkref_stubs.o: $(ORACLE_STUBS) $(ORACLE_PREFIX)
	@mkdir -p $(@D)
	$(CC) $(ORACLE_TEST_CFLAGS) -include $(ORACLE_PREFIX) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

# The test support files (tests/support) see only the pink26 headers: they are
# compiled without the prefix header, which only the oracle test file includes.
build/oracle/test_oracle_%: tests/oracle/test_oracle_%.c $(ORACLE_PREFIX) build/oracle/libpinkref.a build/libpink26.a $(TEST_SUPPORT) $(TEST_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(ORACLE_TEST_CFLAGS) -MMD -MP -MT $@ -MF $@.d $< $(TEST_SUPPORT) build/oracle/libpinkref.a build/libpink26.a -lm -o $@

# The committed prefix header must list exactly the symbols of the vendored files:
# regenerate it into build/ and compare. Fix with tests/oracle/make_prefix_header.sh.
check-oracle-prefix:
	@mkdir -p build/oracle
	@CC="$(CC)" ORACLE_CFLAGS="$(ORACLE_BASE_CFLAGS)" tests/oracle/make_prefix_header.sh build/oracle/pinkref_prefix.check.h
	@diff -u $(ORACLE_PREFIX) build/oracle/pinkref_prefix.check.h || { \
	  echo "error: $(ORACLE_PREFIX) is stale: run tests/oracle/make_prefix_header.sh and commit it" >&2; exit 1; }

oracle: check-oracle-prefix $(ORACLE_BINS)
	@mkdir -p build/oracle/tmp
	@set -e; for t in $(ORACLE_BINS); do echo "== $$t"; ./$$t; done

# Fuzzing (libFuzzer): library sources are rebuilt with the fuzzer runtime.
# Apple's /usr/bin/clang has no libFuzzer: use make fuzz FUZZ_CC=/opt/homebrew/opt/llvm/bin/clang
FUZZ_CC      ?= clang
FUZZ_SECONDS ?= 60
FUZZ_CFLAGS  = $(CFLAGS_BASE) -fsanitize=fuzzer,address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer -g -O1
FUZZ_OBJS    = $(patsubst src/%.c,build-fuzz/obj/%.o,$(SRCS))

build-fuzz/obj/%.o: src/%.c
	@mkdir -p $(@D)
	$(FUZZ_CC) $(FUZZ_CFLAGS) $(call pink_flags,$<) -MMD -MP -MT $@ -MF $@.d -c $< -o $@

build-fuzz/fuzz_pgm_read: tests/fuzz/fuzz_pgm_read.c $(FUZZ_OBJS)
	@mkdir -p $(@D)
	$(FUZZ_CC) $(FUZZ_CFLAGS) -MMD -MP -MT $@ -MF $@.d $< $(FUZZ_OBJS) -o $@

# The fuzzer writes new inputs into its corpus directory: work on a copy so
# tests/fuzz/corpus stays limited to the seed files.
fuzz: build-fuzz/fuzz_pgm_read
	@mkdir -p build-fuzz/corpus
	cp -n tests/fuzz/corpus/* build-fuzz/corpus/ 2>/dev/null || true
	./build-fuzz/fuzz_pgm_read -max_total_time=$(FUZZ_SECONDS) -max_len=4096 -artifact_prefix=build-fuzz/ build-fuzz/corpus

-include $(OBJS:=.d) $(ASAN_OBJS:=.d) $(TEST_BINS:=.d) build/exhaustive_3d.d build/test_parallel_cliques_3d.d build/test_parallel_skeleton_full.d build/test_critical_kernel_reference_3d.d $(ASAN_TEST_BINS:=.d) $(ORACLE_OBJS:=.d) $(ORACLE_BINS:=.d) $(FUZZ_OBJS:=.d) $(RELEASE_OBJS:=.d) build-fuzz/fuzz_pgm_read.d

# Formatting (clang-format, rules in .clang-format). Only pink26-owned code:
# the files of OWNED_LEGACY (src/legacy) are ours; other files under src/legacy/ come from Pink.
# Pink headers (src/legacy/include), pink_ref and the fuzz corpus keep their
# original form. On macOS: make format CLANG_FORMAT=/opt/homebrew/opt/llvm/bin/clang-format
CLANG_FORMAT ?= clang-format
# The vendored tests/include/minunit.h stays byte-identical to upstream.
FORMAT_FILES = $(filter-out tests/include/minunit.h, \
               $(wildcard include/pink26/*.h src/include/*.h src/core/*.c $(OWNED_LEGACY_FILES) python/bindings/*.cpp python/bindings/*.h \
                          tests/include/*.h tests/c/*.c tests/support/*.c tests/exhaustive/*.c tests/oracle/*.c tests/fuzz/*.c))

format:
	$(CLANG_FORMAT) -i $(FORMAT_FILES)

format-check:
	$(CLANG_FORMAT) --dry-run --Werror $(FORMAT_FILES)

# Every file is valid UTF-8, without BOM, U+FFFD or mojibake (see tests/check_encoding.sh).
check-encoding:
	sh tests/check_encoding.sh

# C API reference (Doxygen) in build/docs/html/index.html; fails on any
# undocumented public symbol (see Doxyfile).
DOXYGEN ?= doxygen
P26_VERSION := $(shell sed -n 's/^version = "\(.*\)"/\1/p' pyproject.toml)
docs:
	rm -rf build/docs
	mkdir -p build/docs
	P26_VERSION=$(P26_VERSION) $(DOXYGEN) Doxyfile

clean:
	rm -rf build build-asan build-fuzz build-release
