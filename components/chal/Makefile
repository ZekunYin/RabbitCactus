# Makefile for rabbit-cactus components/chal (Zero-HDF5 .chal Columnar Archive & Parallel Interval-Run MAF Suite)
CXX ?= g++
ISA ?= native

ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mfma -mbmi2 -mpopcnt
else
    ISA_FLAGS := -march=native
endif

# Auto-detect zstd headers/libs across standard system paths (/usr) and user conda environments
ifneq ($(wildcard /usr/include/zstd.h),)
    ZSTD_CFLAGS :=
    ZSTD_LIBS   := -lzstd
else ifneq ($(wildcard $(HOME)/anaconda3/include/zstd.h),)
    ZSTD_CFLAGS := -I$(HOME)/anaconda3/include
    ifneq ($(wildcard $(HOME)/anaconda3/lib/libzstd.a),)
        ZSTD_LIBS := $(HOME)/anaconda3/lib/libzstd.a
    else
        ZSTD_LIBS := -L$(HOME)/anaconda3/lib -Wl,-rpath,$(HOME)/anaconda3/lib -lzstd
    endif
else
    ZSTD_CFLAGS :=
    ZSTD_LIBS   := -lzstd
endif

CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -fopenmp $(ISA_FLAGS) $(ZSTD_CFLAGS)
LDFLAGS  ?= -fopenmp

COMMON_OBJS := chal_io.o chal_c2h_builder.o chal_maf_export.o
HEADERS     := chal_format.h chal_cli.h chal_maf_export.h

BINS := \
    rabbit-halAppendCactusSubtree \
    rabbit-halAppendSubtree \
    rabbit-halStats \
    rabbit-halSetMetadata \
    rabbit-hal2fasta \
    rabbit-hal2maf \
    chal2hal

.PHONY: all clean

all: $(BINS)

%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

rabbit-halAppendCactusSubtree: halAppendCactusSubtree_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

rabbit-halAppendSubtree: halAppendSubtree_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

rabbit-halStats: halStats_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

rabbit-halSetMetadata: halSetMetadata_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

rabbit-hal2fasta: hal2fasta_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

rabbit-hal2maf: hal2maf_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

chal2hal: chal2hal_main.o $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(ZSTD_LIBS)

clean:
	rm -f *.o $(BINS)
