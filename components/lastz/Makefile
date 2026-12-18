# Portable high-performance Makefile for RabbitLastz (rabbitlastz / rabbitlastz-fill)
# Auto-selects Intel icx -> clang -> gcc with multi-ISA support:
#   make               (ISA=native: AVX-512BW/VBMI/BITALG/VNNI + BMI2 on supported CPUs)
#   make ISA=avx2      (AVX2 + BMI2 + FMA, portable across x86-64 v3 CPUs)
#   make ISA=scalar    (Portable baseline scalar C)
# Zero external library dependencies beyond -lm -lpthread (vendors libdeflate v1.22)

ifeq ($(origin CC),default)
  ifneq ($(wildcard /opt/intel/oneapi/compiler/latest/bin/icx),)
    CC := /opt/intel/oneapi/compiler/latest/bin/icx
  else ifneq ($(wildcard /opt/intel/oneapi/compiler/2024.0/bin/icx),)
    CC := /opt/intel/oneapi/compiler/2024.0/bin/icx
  else ifneq ($(shell command -v icx 2>/dev/null),)
    CC := icx
  else ifneq ($(shell command -v clang 2>/dev/null),)
    CC := clang
  else
    CC := gcc
  endif
endif

ISA ?= native
BASE_INC := -I../../include -Ilz_glue -Ithird_party/libdeflate

NVCC ?= $(shell if [ -x /usr/local/cuda/bin/nvcc ]; then echo /usr/local/cuda/bin/nvcc; elif command -v nvcc >/dev/null 2>&1; then command -v nvcc; fi)
ifeq ($(ISA),scalar)
  ENABLE_CUDA ?= 0
else ifneq ($(NVCC),)
  ENABLE_CUDA ?= 1
else
  ENABLE_CUDA ?= 0
endif
CUDA_ARCH   ?= sm_86
CUDA_LIBDIR ?= $(patsubst %/bin/nvcc,%/lib64,$(NVCC))
ifeq ($(wildcard $(CUDA_LIBDIR)/libcudart_static.a),)
  CUDA_LIBDIR := /usr/local/cuda/lib64
endif

ifeq ($(ENABLE_CUDA),1)
  CUDA_DEFS    := -DRC_ENABLE_CUDA
  CUDA_OBJS    := rc_cuda_lastz.o
  CUDA_LDFLAGS := -L$(CUDA_LIBDIR) -lcudart_static -ldl -lrt -lstdc++
  NVCC_CXX     ?= $(shell if [ -x /opt/rh/gcc-toolset-13/root/usr/bin/g++ ]; then echo /opt/rh/gcc-toolset-13/root/usr/bin/g++; elif [ -x /opt/rh/gcc-toolset-14/root/usr/bin/g++ ]; then echo /opt/rh/gcc-toolset-14/root/usr/bin/g++; else command -v g++; fi)
  NVCCFLAGS    ?= -O3 -std=c++17 -arch=$(CUDA_ARCH) -ccbin "$(NVCC_CXX)" -allow-unsupported-compiler -Xcompiler -fPIC,-Wall,-Wextra $(BASE_INC)
else
  CUDA_DEFS    :=
  CUDA_OBJS    :=
  CUDA_LDFLAGS :=
endif

VERSION_DEFS := \
	-DVERSION_MAJOR="\"1\"" \
	-DVERSION_MINOR="\"04\"" \
	-DVERSION_SUBMINOR="\"60\"" \
	-DREVISION_DATE="\"20260928\"" \
	-DSUBVERSION_REV="\"\""

ASM_NO_VPCLMUL  := $(shell printf 'void f(void){__asm__("vpclmulqdq $$0,%%zmm0,%%zmm0,%%zmm0");}\n' | $(CC) -mavx512vl -mvpclmulqdq -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_VPCLMULQDQ)
ASM_NO_AVX512VN := $(shell printf 'void f(void){__asm__("vpdpbusd %%zmm0,%%zmm0,%%zmm0");}\n' | $(CC) -mavx512vnni -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_AVX512VNNI)
ASM_NO_AVXVNNI  := $(shell printf 'void f(void){__asm__("{vex} vpdpbusd %%ymm0,%%ymm0,%%ymm0");}\n' | $(CC) -mavxvnni -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_AVX_VNNI)
ASM_COMPAT_DEFS := $(ASM_NO_VPCLMUL) $(ASM_NO_AVX512VN) $(ASM_NO_AVXVNNI)

BASE_DEFS := -D_FILE_OFFSET_BITS=64 -D_LARGEFILE_SOURCE -Dscore_type=I $(VERSION_DEFS) $(CUDA_DEFS) $(ASM_COMPAT_DEFS) $(BASE_INC)
WARN_BASE := -Wall -Wextra -Wno-unused-parameter -Wno-unused-function -Wno-sign-compare -Wno-unused-but-set-variable

ifeq ($(ISA),avx2)
  ifneq ($(findstring icx,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -mavx2 -mbmi2 -mlzcnt -mpopcnt -mfma -mno-avx512f -fp-model=precise $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -fp-model=precise
  else ifneq ($(findstring clang,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -mavx2 -mbmi2 -mlzcnt -mpopcnt -mfma -mno-avx512f $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -mavx2 -mbmi2 -mlzcnt -mpopcnt -mfma -mno-avx512f
  else
    OPT_CFLAGS  := -O3 -fPIC -mavx2 -mbmi2 -mlzcnt -mpopcnt -mfma -mno-avx512f -flto=auto -ffat-lto-objects $(WARN_BASE)
    OPT_LDFLAGS := -O3 -mavx2 -mbmi2 -mlzcnt -mpopcnt -mfma -mno-avx512f -flto=auto
  endif
else ifeq ($(ISA),scalar)
  ifneq ($(findstring icx,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -mno-avx2 -mno-sse4.1 -fp-model=precise $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -fp-model=precise
  else ifneq ($(findstring clang,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -mno-avx2 -mno-sse4.1 $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -mno-avx2 -mno-sse4.1
  else
    OPT_CFLAGS  := -O3 -fPIC -mno-avx2 -mno-sse4.1 -flto=auto -ffat-lto-objects $(WARN_BASE)
    OPT_LDFLAGS := -O3 -mno-avx2 -mno-sse4.1 -flto=auto
  endif
else
  ifneq ($(findstring icx,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -xHost -fp-model=precise -qopt-zmm-usage=high $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -fp-model=precise
  else ifneq ($(findstring clang,$(CC)),)
    OPT_CFLAGS  := -O3 -fPIC -march=native -mtune=native $(WARN_BASE) -Wno-deprecated-non-prototype
    OPT_LDFLAGS := -O3 -march=native
  else
    ZMM_PREF := $(shell grep -q avx512f /proc/cpuinfo 2>/dev/null && $(CC) -mprefer-vector-width=512 -Werror -x c -c /dev/null -o /dev/null 2>/dev/null && echo -mprefer-vector-width=512)
    OPT_CFLAGS  := -O3 -fPIC -march=native -mtune=native $(ZMM_PREF) -flto=auto -ffat-lto-objects $(WARN_BASE)
    OPT_LDFLAGS := -O3 -march=native $(ZMM_PREF) -flto=auto
  endif
endif

EXTRA_CFLAGS  ?=
EXTRA_LDFLAGS ?=
CFLAGS  ?= $(OPT_CFLAGS) $(BASE_DEFS) $(EXTRA_CFLAGS)
LDFLAGS ?= $(OPT_LDFLAGS) $(EXTRA_LDFLAGS) $(CUDA_LDFLAGS) -lm -lpthread

GLUE_CORE_SRCS = \
	lz_glue/gapped_extend.c \
	lz_glue/segment.c \
	lz_glue/edit_script.c \
	lz_glue/dna_utilities.c \
	lz_glue/sequences.c \
	lz_glue/cigar.c \
	lz_glue/genpaf.c \
	lz_glue/seeds.c \
	lz_glue/utilities.c \
	lz_glue/align_diffs.c \
	lz_glue/identity_dist.c \
	lz_glue/coverage_dist.c \
	lz_glue/continuity_dist.c

GLUE_CLI_SRCS = \
	lz_glue/lastz.c \
	lz_glue/infer_scores.c \
	lz_glue/pos_table.c \
	lz_glue/quantum.c \
	lz_glue/seed_search.c \
	lz_glue/diag_hash.c \
	lz_glue/chain.c \
	lz_glue/tweener.c \
	lz_glue/masking.c \
	lz_glue/output.c \
	lz_glue/gfa.c \
	lz_glue/lav.c \
	lz_glue/axt.c \
	lz_glue/maf.c \
	lz_glue/sam.c \
	lz_glue/text_align.c \
	lz_glue/capsule.c

LDEF_SRCS = \
	third_party/libdeflate/lib/deflate_decompress.c \
	third_party/libdeflate/lib/gzip_decompress.c \
	third_party/libdeflate/lib/zlib_decompress.c \
	third_party/libdeflate/lib/crc32.c \
	third_party/libdeflate/lib/adler32.c \
	third_party/libdeflate/lib/utils.c \
	third_party/libdeflate/lib/x86/cpu_features.c

GLUE_CORE_OBJS     = $(GLUE_CORE_SRCS:.c=.o)
GLUE_CLI_OBJS      = $(GLUE_CLI_SRCS:.c=.o)
GLUE_CLI_LIB_OBJS  = $(filter-out lz_glue/lastz.o,$(GLUE_CLI_OBJS)) lz_glue/lastz_lib.o
CORE_OBJS          = fast_engine.o $(GLUE_CORE_OBJS)
LDEF_OBJS          = $(LDEF_SRCS:.c=.o)

AR     ?= ar
PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin

all: librc_lastz.a rabbitlastz rabbitlastz-fill dropin bench_1core

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

fast_cli_bridge.o: fast_cli_bridge.c p2_tiled_search.h p2_cuda_hybrid.h rc_cuda_lastz.h
	$(CC) $(CFLAGS) -c $< -o $@

rc_cuda_lastz.o: rc_cuda_lastz.cu rc_cuda_lastz.h
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

lz_glue/lastz_lib.o: lz_glue/lastz.c
	$(CC) $(CFLAGS) -DRABBITLASTZ_LIB_MODE -c $< -o $@

librc_lastz.a: rc_lastz_lib.o fast_cli_bridge.o $(CUDA_OBJS) $(GLUE_CLI_LIB_OBJS) $(GLUE_CORE_OBJS) $(LDEF_OBJS)
	rm -f $@
	$(AR) rcs $@ $^

bench_1core: bench_1core.o $(CORE_OBJS)
	$(CC) $^ -o $@ $(OPT_LDFLAGS) $(EXTRA_LDFLAGS) -lm -lpthread

rabbitlastz-fill: alnfill_fast.o $(CORE_OBJS) $(LDEF_OBJS)
	$(CC) $^ -o $@ $(OPT_LDFLAGS) $(EXTRA_LDFLAGS) -lm -lpthread

rabbitlastz: fast_cli_bridge.o $(CUDA_OBJS) $(GLUE_CLI_OBJS) $(GLUE_CORE_OBJS) $(LDEF_OBJS)
	$(CC) $^ -o $@ $(LDFLAGS)

dropin: rabbitlastz rabbitlastz-fill
	mkdir -p dropin
	ln -sfn ../rabbitlastz dropin/lastz
	ln -sfn ../rabbitlastz-fill dropin/alnfill

install: rabbitlastz rabbitlastz-fill
	install -d "$(DESTDIR)$(BINDIR)"
	install -m 0755 rabbitlastz rabbitlastz-fill "$(DESTDIR)$(BINDIR)/"

tests/test_p2_inproc_lib: tests/test_p2_inproc_lib.c librc_lastz.a
	$(CC) $(CFLAGS) $< librc_lastz.a -o $@ $(LDFLAGS)

p2_test: tests/test_p2_inproc_lib rabbitlastz dropin
	./tests/test_p2_inproc_lib
	python3 tests/test_p2_shadow_and_edge.py

test: rabbitlastz rabbitlastz-fill dropin
	python3 tests/run_regression.py

clean:
	rm -f *.o lz_glue/*.o third_party/libdeflate/lib/*.o third_party/libdeflate/lib/x86/*.o \
	      librc_lastz.a bench_1core rabbitlastz rabbitlastz-fill alnfill_fast fast_lastz \
	      tests/test_p2_inproc_lib \
	      *.profraw *.profdata *.gcda *.gcno
	rm -rf dropin

.PHONY: all dropin install test p2_test clean
