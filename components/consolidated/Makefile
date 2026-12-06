# rabbit-cactus components/consolidated/Makefile
# Self-contained, parallel-safe build for dropin/cactus_consolidated (bin/rabbit-consolidated)
# Pinned to Progressive Cactus 94b1d5b6 with zero libxml2 / HDF5 build-time dependencies.

CC      ?= gcc
CXX     ?= g++
AR      ?= ar
RANLIB  ?= ranlib

UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),x86_64)
  ARCH_FLAGS ?= -march=native
  ABPOA_SIMD_DEF := -D__AVX2__
  MINIPOA_SIMD_FLAGS := -mavx2 -DENABLE_AVX2
  LOOP_ALIGN := $(shell $(CC) -falign-loops=32 -Werror -x c -c /dev/null -o /dev/null 2>/dev/null && echo -falign-loops=32)
else ifeq ($(UNAME_M),aarch64)
  ARCH_FLAGS ?= -march=armv8-a+simd
  ABPOA_SIMD_DEF := -D__AVX2__ -DUSE_SIMDE -DSIMDE_ENABLE_NATIVE_ALIASES
  MINIPOA_SIMD_FLAGS := -march=armv8-a+simd -DENABLE_SSE2 -DUSE_SIMDE -DSIMDE_ENABLE_NATIVE_ALIASES
  LOOP_ALIGN :=
else
  ARCH_FLAGS ?= -O3
  ABPOA_SIMD_DEF := -D__SSE2__ -DUSE_SIMDE -DSIMDE_ENABLE_NATIVE_ALIASES
  MINIPOA_SIMD_FLAGS := -msse4.1 -DENABLE_SSE2
  LOOP_ALIGN :=
endif

ROOT_DIR   := $(abspath ../..)
BIN_DIR    := $(ROOT_DIR)/bin
DROPIN_DIR := $(ROOT_DIR)/dropin
BUILD_DIR  := build
LIB_DIR    := $(BUILD_DIR)/lib

COMMON_OPT := -O3 $(ARCH_FLAGS) -g -fopenmp -fno-strict-aliasing -funroll-loops -fno-semantic-interposition -fsigned-char -DNDEBUG

ifeq ($(wildcard /usr/include/zlib.h),)
  ifneq ($(wildcard $(HOME)/anaconda3/include/zlib.h),)
    EXT_INC := -I$(HOME)/anaconda3/include
    EXT_LIB := -L$(HOME)/anaconda3/lib -Wl,-rpath,$(HOME)/anaconda3/lib
  endif
endif

INC_FLAGS := \
  $(EXT_INC) \
  -Icactus/api/inc \
  -Icactus/api/impl \
  -Icactus/setup/inc \
  -Icactus/caf/inc \
  -Icactus/bar/inc \
  -Icactus/hal/inc \
  -Icactus/reference/inc \
  -Icactus/pipeline/inc \
  -Ideps/sonLib/C/inc \
  -Ideps/sonLib/C/impl \
  -Ideps/sonLib/externalTools/cutest \
  -Ideps/sonLib/externalTools/quicktree_1.1/include \
  -Ideps/pinchesAndCacti/inc \
  -Ideps/matchingAndOrdering/inc \
  -Ideps/matchingAndOrdering/impl \
  -Ideps/cPecan/inc \
  -Ideps/paffy/inc \
  -Ideps/abPOA/include \
  -Ideps/minipoa/include \
  -Ideps/mimalloc/include

CACTUS_CFLAGS := $(COMMON_OPT) -std=gnu99 $(INC_FLAGS) $(ABPOA_SIMD_DEF) -DHAVE_MINIPOA -Wno-unused-function -Wno-deprecated-declarations
CACTUS_CXXFLAGS := $(COMMON_OPT) -std=gnu++14 $(INC_FLAGS) -Wno-deprecated-declarations

# 0. mimalloc high-performance lock-free thread-local allocator override
MIMALLOC_OBJ := $(BUILD_DIR)/deps/mimalloc/src/static.o

# 1. sonLib + cutest + quicktree
SONLIB_C_SRCS := $(wildcard deps/sonLib/C/impl/*.c)
SONLIB_CPP_SRCS := $(wildcard deps/sonLib/C/impl/*.cpp)
QUICKTREE_SRCS := \
  deps/sonLib/externalTools/quicktree_1.1/src/buildtree.c \
  deps/sonLib/externalTools/quicktree_1.1/src/cluster.c \
  deps/sonLib/externalTools/quicktree_1.1/src/distancemat.c \
  deps/sonLib/externalTools/quicktree_1.1/src/options.c \
  deps/sonLib/externalTools/quicktree_1.1/src/sequence.c \
  deps/sonLib/externalTools/quicktree_1.1/src/tree.c \
  deps/sonLib/externalTools/quicktree_1.1/src/util.c
CUTEST_SRCS := deps/sonLib/externalTools/cutest/CuTest.c

SONLIB_OBJS := \
  $(patsubst %.c,$(BUILD_DIR)/%.o,$(SONLIB_C_SRCS)) \
  $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(SONLIB_CPP_SRCS)) \
  $(patsubst %.c,$(BUILD_DIR)/%.o,$(QUICKTREE_SRCS))
CUTEST_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(CUTEST_SRCS))

# 2. Submodule C libraries
PINCHES_SRCS := $(wildcard deps/pinchesAndCacti/impl/*.c)
MATCHING_SRCS := $(wildcard deps/matchingAndOrdering/impl/*.c)
CPECAN_SRCS := $(wildcard deps/cPecan/impl/*.c)
PAFFY_SRCS := $(wildcard deps/paffy/impl/*.c)

PINCHES_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(PINCHES_SRCS))
MATCHING_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(MATCHING_SRCS))
CPECAN_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(CPECAN_SRCS))
PAFFY_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(PAFFY_SRCS))

# 3. abPOA (multi-SIMD runtime dispatch on x86_64)
ABPOA_BASIC_SRCS := \
  deps/abPOA/src/abpoa_align.c \
  deps/abPOA/src/abpoa_graph.c \
  deps/abPOA/src/abpoa_plot.c \
  deps/abPOA/src/abpoa_seed.c \
  deps/abPOA/src/abpoa_seq.c \
  deps/abPOA/src/abpoa_output.c \
  deps/abPOA/src/abpoa_simd.c \
  deps/abPOA/src/kalloc.c \
  deps/abPOA/src/kstring.c \
  deps/abPOA/src/utils.c
ABPOA_BASIC_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(ABPOA_BASIC_SRCS))

ifeq ($(UNAME_M),x86_64)
ABPOA_SIMD_OBJS := \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_sse2.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_sse41.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_avx2.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_avx512bw.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_sse2.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_sse41.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_avx2.o \
  $(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_avx512bw.o
else
ABPOA_SIMD_OBJS := $(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd.o
endif
ABPOA_OBJS := $(ABPOA_BASIC_OBJS) $(ABPOA_SIMD_OBJS)

# 4. minipoa
MINIPOA_CPP_SRCS := \
  deps/minipoa/src/align.cpp \
  deps/minipoa/src/graph.cpp \
  deps/minipoa/src/file_io.cpp \
  deps/minipoa/src/lchain.cpp \
  deps/minipoa/src/mem_alloc_utils.cpp \
  deps/minipoa/src/minimizer.cpp \
  deps/minipoa/src/sequence.cpp \
  deps/minipoa/src/minipoa_c.cpp
MINIPOA_C_SRCS := \
  deps/minipoa/src/kalloc.c \
  deps/minipoa/src/kstring.c \
  deps/minipoa/src/utils.c
MINIPOA_OBJS := \
  $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(MINIPOA_CPP_SRCS)) \
  $(patsubst %.c,$(BUILD_DIR)/%.o,$(MINIPOA_C_SRCS))

# 5. Cactus internal modules
API_SRCS := $(wildcard cactus/api/impl/cactus*.c)
SETUP_SRCS := $(wildcard cactus/setup/impl/*.c)
CAF_SRCS := $(wildcard cactus/caf/impl/*.c)
BAR_SRCS := $(wildcard cactus/bar/impl/*.c)
HAL_SRCS := $(wildcard cactus/hal/impl/*.c)
REF_SRCS := $(wildcard cactus/reference/impl/*.c)
PIPE_SRCS := cactus/pipeline/cactus_consolidated.c $(wildcard cactus/pipeline/impl/*.c)

API_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(API_SRCS))
SETUP_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(SETUP_SRCS))
CAF_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(CAF_SRCS))
BAR_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(BAR_SRCS))
HAL_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(HAL_SRCS))
REF_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(REF_SRCS))
PIPE_OBJS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(PIPE_SRCS))

ARCHIVES := \
  $(LIB_DIR)/stCactusToHal.a \
  $(LIB_DIR)/stReference.a \
  $(LIB_DIR)/cactusBarLib.a \
  $(LIB_DIR)/stCaf.a \
  $(LIB_DIR)/stCactusSetup.a \
  $(LIB_DIR)/cactusLib.a \
  $(LIB_DIR)/stPinchesAndCacti.a \
  $(LIB_DIR)/matchingAndOrdering.a \
  $(LIB_DIR)/cPecanLib.a \
  $(LIB_DIR)/stPaf.a \
  $(LIB_DIR)/sonLib.a \
  $(LIB_DIR)/cuTest.a \
  $(LIB_DIR)/libabpoa.a \
  $(LIB_DIR)/libminipoa.a

TARGET_BIN := $(BIN_DIR)/rabbit-consolidated
DROPIN_BIN := $(DROPIN_DIR)/cactus_consolidated

.PHONY: all dropin clean

all: $(TARGET_BIN)

dropin: $(DROPIN_BIN)

$(DROPIN_BIN): $(TARGET_BIN)
	@mkdir -p $(DROPIN_DIR)
	ln -sf ../bin/rabbit-consolidated $(DROPIN_BIN)

$(TARGET_BIN): $(MIMALLOC_OBJ) $(PIPE_OBJS) $(ARCHIVES)
	@mkdir -p $(BIN_DIR)
	$(CXX) $(COMMON_OPT) -o $@ $(MIMALLOC_OBJ) $(PIPE_OBJS) \
	  -Wl,--start-group \
	  $(LIB_DIR)/stCactusToHal.a \
	  $(LIB_DIR)/stReference.a \
	  $(LIB_DIR)/cactusBarLib.a \
	  $(LIB_DIR)/stCaf.a \
	  $(LIB_DIR)/stCactusSetup.a \
	  $(LIB_DIR)/cactusLib.a \
	  $(LIB_DIR)/stPinchesAndCacti.a \
	  $(LIB_DIR)/matchingAndOrdering.a \
	  $(LIB_DIR)/cPecanLib.a \
	  $(LIB_DIR)/stPaf.a \
	  $(LIB_DIR)/sonLib.a \
	  $(LIB_DIR)/cuTest.a \
	  -Wl,--end-group \
	  $(LIB_DIR)/libabpoa.a \
	  $(LIB_DIR)/libminipoa.a \
	  $(EXT_LIB) -lz -lbz2 -lpthread -ldl -lm

# Archive rules
$(LIB_DIR)/sonLib.a: $(SONLIB_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/cuTest.a: $(CUTEST_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stPinchesAndCacti.a: $(PINCHES_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/matchingAndOrdering.a: $(MATCHING_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/cPecanLib.a: $(CPECAN_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stPaf.a: $(PAFFY_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/libabpoa.a: $(ABPOA_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/libminipoa.a: $(MINIPOA_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/cactusLib.a: $(API_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stCactusSetup.a: $(SETUP_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stCaf.a: $(CAF_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/cactusBarLib.a: $(BAR_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stCactusToHal.a: $(HAL_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

$(LIB_DIR)/stReference.a: $(REF_OBJS)
	@mkdir -p $(LIB_DIR)
	rm -f $@ && $(AR) rcs $@ $^

# Specialized compilation rule for mimalloc static override (strictly release mode: -DNDEBUG -DMI_DEBUG=0)
$(MIMALLOC_OBJ): deps/mimalloc/src/static.c
	@mkdir -p $(dir $@)
	$(CC) -O3 $(ARCH_FLAGS) -g -DNDEBUG -DMI_DEBUG=0 -DMI_MALLOC_OVERRIDE -fPIC -ftls-model=initial-exec -Wno-unused-function -Ideps/mimalloc/include -Ideps/mimalloc/src -c $< -o $@

# Specialized compilation rules for abPOA & minipoa
ABPOA_CFLAGS := -O3 -g -Wall -Wno-unused-function -Wno-misleading-indentation $(ABPOA_SIMD_DEF) $(EXT_INC) -Ideps/abPOA/include -Ideps/abPOA/src

$(BUILD_DIR)/deps/abPOA/src/%.o: deps/abPOA/src/%.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) $(ARCH_FLAGS) -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_sse2.o: deps/abPOA/src/abpoa_align_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) $(LOOP_ALIGN) -DABPOA_SIMD_DISPATCH -msse2 -U__SSE4_1__ -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_sse41.o: deps/abPOA/src/abpoa_align_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) $(LOOP_ALIGN) -DABPOA_SIMD_DISPATCH -msse4.1 -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_avx2.o: deps/abPOA/src/abpoa_align_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) $(LOOP_ALIGN) -DABPOA_SIMD_DISPATCH -mavx2 -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_align_simd_avx512bw.o: deps/abPOA/src/abpoa_align_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) $(LOOP_ALIGN) -DABPOA_SIMD_DISPATCH -mavx512bw -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_sse2.o: deps/abPOA/src/abpoa_dispatch_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) -DABPOA_SIMD_DISPATCH -msse2 -U__SSE4_1__ -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_sse41.o: deps/abPOA/src/abpoa_dispatch_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) -DABPOA_SIMD_DISPATCH -msse4.1 -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_avx2.o: deps/abPOA/src/abpoa_dispatch_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) -DABPOA_SIMD_DISPATCH -mavx2 -c $< -o $@

$(BUILD_DIR)/deps/abPOA/src/abpoa_dispatch_simd_avx512bw.o: deps/abPOA/src/abpoa_dispatch_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(ABPOA_CFLAGS) -DABPOA_SIMD_DISPATCH -mavx512bw -c $< -o $@

$(BUILD_DIR)/deps/minipoa/src/%.o: deps/minipoa/src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) -O3 -g $(EXT_INC) -Ideps/minipoa/include $(MINIPOA_SIMD_FLAGS) -fopenmp -std=c++11 -c $< -o $@

$(BUILD_DIR)/deps/minipoa/src/%.o: deps/minipoa/src/%.c
	@mkdir -p $(dir $@)
	$(CC) -O3 -g $(EXT_INC) -Ideps/minipoa/include $(MINIPOA_SIMD_FLAGS) -std=gnu11 -c $< -o $@

# Generic rules for Cactus + sonLib + cPecan + pinchesAndCacti + matchingAndOrdering + paffy
$(BUILD_DIR)/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(CACTUS_CFLAGS) -c $< -o $@

$(BUILD_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CACTUS_CXXFLAGS) -c $< -o $@

clean:
	rm -rf $(BUILD_DIR) $(TARGET_BIN) $(DROPIN_BIN)
