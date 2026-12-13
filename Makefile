# RapidMACS — standalone MACS3-compatible peak caller
# Produces:
#   lib/librapidmacs.a — static library
#   bin/rapidmacs      — standalone CLI
#
# htslib is referenced as a git submodule under third_party/htslib (pinned
# at tag 1.23). Set HTSLIB_DIR to point at an alternate build (e.g. an
# already-built copy in a sibling Chromap-suite checkout).

CXX ?= g++
AR ?= ar

# By default we link against system-installed htslib (libhts-dev provides
# kfunc.h and libhts.so). For a self-contained build, point HTSLIB_DIR at
# a built copy of third_party/htslib (or any other htslib install).
HTSLIB_DIR ?=
# Directory containing a selected libdeflate shared library. Keep the
# executable's decoder selection reproducible without changing system HTSlib.
LIBDEFLATE_DIR ?=

# -msse4.1 is an x86 flag and aarch64 compilers reject it. No source file uses
# SSE intrinsics, so it is simply omitted off x86; the build is portable.
# Override CXXFLAGS entirely to take control.
BUILD_ARCH := $(shell uname -m)
ifneq (,$(filter x86_64 amd64 i386 i686,$(BUILD_ARCH)))
ARCH_CXXFLAGS := -msse4.1
else
ARCH_CXXFLAGS :=
endif

# OpenMP. GCC, and clang on Linux, take -fopenmp for compiling and linking.
# Apple's clang ships without an OpenMP runtime: it needs libomp
# (brew install libomp) and the flag handed to the preprocessor. Homebrew GCC
# (make CXX=g++-15) takes the plain flag on macOS as well. Override
# OPENMP_CXXFLAGS and OPENMP_LDFLAGS to take control.
BUILD_OS := $(shell uname -s)
ifeq ($(BUILD_OS),Darwin)
ifneq (,$(findstring clang,$(shell $(CXX) --version 2>/dev/null)))
LIBOMP_PREFIX ?= $(shell brew --prefix libomp 2>/dev/null)
OPENMP_CXXFLAGS ?= -Xpreprocessor -fopenmp $(if $(LIBOMP_PREFIX),-I$(LIBOMP_PREFIX)/include)
OPENMP_LDFLAGS ?= $(if $(LIBOMP_PREFIX),-L$(LIBOMP_PREFIX)/lib) -lomp
endif
endif
OPENMP_CXXFLAGS ?= -fopenmp
OPENMP_LDFLAGS ?= -fopenmp

CXXFLAGS ?= -std=c++11 -Wall -Wextra -O3 $(OPENMP_CXXFLAGS) $(ARCH_CXXFLAGS)

# No floating-point contraction. Where the processor has the instruction (always
# on 64-bit ARM; on x86-64 with -mfma or -march=native) a compiler may fuse a
# multiplication and an addition into one, which rounds once instead of twice.
# --call-summits --macs3-legacy-summits computes the smoothed slope in floating
# point in the order of one library's dot product: fused where that kernel
# fuses (std::fma, by name) and nowhere else. Contraction would fuse the rest
# and round a slope that is exactly 0 differently. (The other modes compute the
# slope exactly.) With contraction off every build writes the same files. It
# is kept out of CXXFLAGS so that overriding CXXFLAGS does not drop it.
FP_CXXFLAGS := -ffp-contract=off
CPPFLAGS_LOCAL = -Iinclude
DEPFLAGS = -MMD -MP
LDFLAGS_LOCAL = -lhts -lm -lz -lpthread $(OPENMP_LDFLAGS)

ifneq ($(strip $(HTSLIB_DIR)),)
CPPFLAGS_LOCAL += -I$(HTSLIB_DIR)
LDFLAGS_LOCAL := -L$(HTSLIB_DIR) $(LDFLAGS_LOCAL)
else ifeq ($(BUILD_OS),Darwin)
# Homebrew's htslib is outside the compiler's default search path on Apple
# silicon (/opt/homebrew), so point at it when HTSLIB_DIR is not given.
HTSLIB_PREFIX ?= $(shell brew --prefix htslib 2>/dev/null)
ifneq ($(strip $(HTSLIB_PREFIX)),)
CPPFLAGS_LOCAL += -I$(HTSLIB_PREFIX)/include
LDFLAGS_LOCAL := -L$(HTSLIB_PREFIX)/lib $(LDFLAGS_LOCAL)
endif
endif

ifneq ($(strip $(LIBDEFLATE_DIR)),)
LDFLAGS_LOCAL += -L$(LIBDEFLATE_DIR) -Wl,--no-as-needed -ldeflate -Wl,--as-needed -Wl,-rpath,$(LIBDEFLATE_DIR)
endif

OBJDIR = build
LIBDIR = lib
BINDIR = bin

LIB_SOURCES = \
    src/bam_stream_peaks.cc \
    src/bampe_stream.cc \
    src/barcode_set.cc \
    src/bdgpeakcall.cc \
    src/binned_signal.cc \
    src/call_peaks.cc \
    src/frag_compact_store.cc \
    src/fragment_input.cc \
    src/fragments.cc \
    src/fragments_parallel.cc \
    src/macs3_bed_callpeak.cc \
    src/macs3_frag_peak_pipeline.cc \
    src/macs3_frag_workspace.cc \
    src/macs3_frag_sweep.cc \
    src/macs3_pos_array.cc \
    src/peak_io.cc \
    src/se_stream.cc \
    src/signac_bed_projection.cc \
    src/stage_profile.cc \
    src/streaming.cc

LIB_OBJS = $(patsubst src/%.cc,$(OBJDIR)/%.o,$(LIB_SOURCES))

CLI_OBJ = $(OBJDIR)/cli_rapidmacs.o

LIB = $(LIBDIR)/librapidmacs.a
CLI = $(BINDIR)/rapidmacs

.PHONY: all clean rapidmacs librapidmacs \
        test test-unit test-stream-bedgraphs \
        test-legacy-streaming-100k test-macs3-frag-100k \
        test-chipseq test-cutrun test-keepdup test-singleton-parity test-frag-max-count \
        test-single-end test-genome-size test-local-windows test-text-fragments test-macs2 test-frag-barcodes \
        test-callpeak

all: rapidmacs

librapidmacs: $(LIB)

rapidmacs: $(CLI)

$(LIB): $(LIB_OBJS) | $(LIBDIR)
	$(AR) rcs $@ $^

$(CLI): $(CLI_OBJ) $(LIB) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $(CLI_OBJ) $(LIB) -o $@ $(LDFLAGS_LOCAL)

$(CLI_OBJ): cli/rapidmacs.cc | $(OBJDIR)
	$(CXX) $(CXXFLAGS) $(FP_CXXFLAGS) $(CPPFLAGS_LOCAL) $(DEPFLAGS) -c $< -o $@

$(OBJDIR)/%.o: src/%.cc | $(OBJDIR)
	$(CXX) $(CXXFLAGS) $(FP_CXXFLAGS) $(CPPFLAGS_LOCAL) $(DEPFLAGS) -c $< -o $@

-include $(LIB_OBJS:.o=.d) $(CLI_OBJ:.o=.d)

$(OBJDIR) $(LIBDIR) $(BINDIR):
	mkdir -p $@

# 100K parity smoke for the LEGACY custom caller path (--out-prefix). Exercises
# the streaming legacy-caller path (uint16 bins, sliding-window lambda).
test-legacy-streaming-100k: $(CLI)
	tests/run_100k_legacy_caller_smoke.sh

# 100K parity smoke for the MACS3 FRAG path (--macs3-frag-narrowpeak +
# --macs3-frag-summits) — the path libchromap calls in production. Currently
# still runs in-memory.
test-macs3-frag-100k: $(CLI)
	tests/run_100k_macs3_frag_smoke.sh

test-chipseq: $(CLI)
	tests/run_chipseq_smoke.sh
	tests/run_pooled_bam_smoke.sh

test-cutrun: $(CLI)
	tests/run_cutrun_smoke.sh

test-keepdup: $(CLI)
	tests/run_keepdup_regression.sh

test-singleton-parity: $(CLI)
	tests/run_singleton_parity.sh

test-stream-bedgraphs: $(CLI)
	python3 tests/check_stream_bedgraphs.py

test-single-end: $(CLI)
	tests/run_single_end_parity.sh

test-text-fragments: $(CLI)
	tests/run_text_fragments_parity.sh

test-genome-size: $(CLI)
	tests/run_genome_size.sh

test-local-windows: $(CLI)
	tests/run_local_windows.sh

test-macs2: $(CLI)
	tests/run_macs2.sh

test-frag-max-count: $(CLI)
	tests/run_frag_max_count_parity.sh

test-frag-barcodes: $(CLI)
	tests/run_frag_barcodes.sh

test-callpeak: $(CLI)
	tests/run_callpeak_cli.sh

# Unit tests (compiled binaries under build/tests/, run sequentially).
test-unit: $(LIB)
	CXX="$(CXX)" OPENMP_CXXFLAGS="$(OPENMP_CXXFLAGS)" OPENMP_LDFLAGS="$(OPENMP_LDFLAGS)" \
	TEST_CPPFLAGS="$(filter -I%,$(CPPFLAGS_LOCAL))" TEST_LDFLAGS="$(filter -L%,$(LDFLAGS_LOCAL))" \
	tests/run_unit_tests.sh

test: test-unit test-stream-bedgraphs test-keepdup test-singleton-parity test-single-end test-text-fragments test-genome-size test-local-windows test-macs2 test-frag-max-count test-frag-barcodes test-callpeak \
      test-legacy-streaming-100k test-macs3-frag-100k test-chipseq test-cutrun

clean:
	rm -rf $(OBJDIR) $(LIBDIR) $(BINDIR)
