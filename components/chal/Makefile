# Makefile for rabbit-cactus components/chal
# Zero-HDF5 .chal Columnar Archive + Parallel Interval-Run MAF + Fused In-Memory taffy norm/sort/BGZF
CC  ?= gcc
CXX ?= g++
AR  ?= ar
ISA ?= native

ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mfma -mbmi2 -mpopcnt
else
    ISA_FLAGS := -march=native
endif

CONS_DIR     := ../consolidated
ZSTD_INC     := -I../../deps/zstd
DEFLATE_INC  := -I../../deps/libdeflate
SONLIB_INC   := -I$(CONS_DIR)/deps/sonLib/C/inc
ABPOA_INC    := -I$(CONS_DIR)/deps/abPOA/include
TAFFY_INC    := -Itaffy/inc

INC_FLAGS := -I../../include $(ZSTD_INC) $(DEFLATE_INC) $(SONLIB_INC) $(ABPOA_INC) $(TAFFY_INC)

CFLAGS   ?= -O3 $(ISA_FLAGS) -fopenmp -fPIC -DNDEBUG $(INC_FLAGS) -w
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -fopenmp -fPIC -DNDEBUG $(ISA_FLAGS) $(INC_FLAGS)
LDFLAGS  ?= -fopenmp

ifneq ($(wildcard /usr/include/zlib.h),)
    ZLIB_LIBS := -lz
else ifneq ($(wildcard $(HOME)/anaconda3/lib/libz.a),)
    ZLIB_LIBS := $(HOME)/anaconda3/lib/libz.a
else ifneq ($(wildcard $(HOME)/anaconda3/include/zlib.h),)
    ZLIB_LIBS := -L$(HOME)/anaconda3/lib -Wl,-rpath,$(HOME)/anaconda3/lib -lz
else
    ZLIB_LIBS := -lz
endif

VENDOR_LIBS := \
    ../../deps/zstd/libzstd.a \
    ../../deps/libdeflate/libdeflate.a \
    $(CONS_DIR)/build/lib/libabpoa.a \
    $(CONS_DIR)/build/lib/sonLib.a \
    $(ZLIB_LIBS) -lm -lpthread

CHAL_CORE_OBJS := \
    chal_io.o \
    chal_c2h_builder.o \
    chal_maf_export.o \
    chal_taffy_bridge.o

TAFFY_CORE_SRCS := \
    taffy/impl/alignment_block.c \
    taffy/impl/block_reader.c \
    taffy/impl/line_iterator.c \
    taffy/impl/maf.c \
    taffy/impl/merge_adjacent_alignments.c \
    taffy/impl/ond.c \
    taffy/impl/paf.c \
    taffy/impl/prefix_sort.c \
    taffy/impl/remote_io.c \
    taffy/impl/taf.c \
    taffy/impl/tai.c \
    taffy/impl/wiggle.c \
    taffy/taf_annotate.c \
    taffy/taf_index.c \
    taffy/taf_norm.c \
    taffy/taf_sort.c \
    taffy/taf_stats.c \
    taffy/taf_view.c

TAFFY_CORE_OBJS := $(TAFFY_CORE_SRCS:.c=.o)

HEADERS := chal_format.h chal_cli.h chal_maf_export.h chal_taffy_bridge.h

BINS := \
    rabbit-halAppendCactusSubtree \
    rabbit-halAppendSubtree \
    rabbit-halStats \
    rabbit-halSetMetadata \
    rabbit-hal2fasta \
    rabbit-hal2maf \
    rabbit-taffy \
    rabbit-cactus-hal2maf \
    chal2hal

.PHONY: all clean

all: librc_chal.a $(BINS)

%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

taffy/%.o: taffy/%.c
	$(CC) $(CFLAGS) -c $< -o $@

librc_chal.a: $(CHAL_CORE_OBJS) $(TAFFY_CORE_OBJS)
	rm -f $@
	$(AR) rcs $@ $^

rabbit-halAppendCactusSubtree: halAppendCactusSubtree_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) halAppendCactusSubtree_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-halAppendSubtree: halAppendSubtree_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) halAppendSubtree_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-halStats: halStats_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) halStats_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-halSetMetadata: halSetMetadata_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) halSetMetadata_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-hal2fasta: hal2fasta_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) hal2fasta_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-hal2maf: hal2maf_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) hal2maf_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-taffy: taffy_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) taffy_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

rabbit-cactus-hal2maf: cactus_hal2maf_main.cpp librc_chal.a
	$(CXX) $(CXXFLAGS) cactus_hal2maf_main.cpp librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

chal2hal: chal2hal_main.o librc_chal.a
	$(CXX) $(CXXFLAGS) chal2hal_main.o librc_chal.a -o $@ $(LDFLAGS) $(VENDOR_LIBS)

clean:
	rm -f *.o taffy/*.o taffy/impl/*.o librc_chal.a $(BINS)
