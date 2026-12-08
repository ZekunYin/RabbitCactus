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

CONS_DIR := ../consolidated
INC_DIRS := -I../../include \
            -I$(CONS_DIR)/deps/paffy/inc \
            -I$(CONS_DIR)/deps/sonLib/C/inc

EXTRA_CFLAGS   ?=
EXTRA_CXXFLAGS ?=
EXTRA_LDFLAGS  ?=
CFLAGS   ?= -O3 $(ISA_FLAGS) -fopenmp -fPIC -DNDEBUG $(INC_DIRS) $(EXTRA_CFLAGS)
CXXFLAGS ?= -O3 -std=c++17 $(ISA_FLAGS) -fopenmp -fPIC -DNDEBUG $(INC_DIRS) $(EXTRA_CXXFLAGS)
LDFLAGS  ?= -fopenmp $(EXTRA_LDFLAGS)

STATIC_LIBS := \
    $(CONS_DIR)/build/lib/stPaf.a \
    $(CONS_DIR)/build/lib/sonLib.a \
    $(CONS_DIR)/build/deps/mimalloc/src/static.o \
    -lm -lpthread

.PHONY: all clean

all: librc_paffy.a rabbit-paffy rabbit-faffy

rc_paffy_mem.o: rc_paffy_mem.cpp ../../include/rc_core/rc_paffy_api.h
	$(CXX) $(CXXFLAGS) -c $< -o $@

paffy_main.o: paffy_main.c
	$(CC) $(CFLAGS) -c $< -o $@

faffy_main.o: faffy_main.c
	$(CC) $(CFLAGS) -c $< -o $@

librc_paffy.a: rc_paffy_mem.o
	rm -f $@
	$(AR) rcs $@ rc_paffy_mem.o

rabbit-paffy: paffy_main.o librc_paffy.a
	$(CXX) $(CXXFLAGS) paffy_main.o librc_paffy.a $(STATIC_LIBS) -o $@ $(LDFLAGS)

rabbit-faffy: faffy_main.o librc_paffy.a
	$(CXX) $(CXXFLAGS) faffy_main.o librc_paffy.a $(STATIC_LIBS) -o $@ $(LDFLAGS)

clean:
	rm -f *.o librc_paffy.a rabbit-paffy rabbit-faffy
