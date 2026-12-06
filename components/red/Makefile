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

CXXFLAGS ?= -O3 -std=c++17 -fopenmp $(ISA_FLAGS) -fPIC -DNDEBUG -I../../include
LDFLAGS  ?= -fopenmp

RED_CORE_SRCS := \
    src/exception/FileDoesNotExistException.cpp \
    src/exception/InvalidInputException.cpp \
    src/exception/InvalidOperationException.cpp \
    src/exception/InvalidOrderOfOperationsException.cpp \
    src/exception/InvalidScoreException.cpp \
    src/exception/InvalidStateException.cpp \
    src/utility/EmptyLocation.cpp \
    src/utility/Location.cpp \
    src/utility/Util.cpp \
    src/nonltr/ChromDetectorMaxima.cpp \
    src/nonltr/ChromListMaker.cpp \
    src/nonltr/Chromosome.cpp \
    src/nonltr/ChromosomeOneDigit.cpp \
    src/nonltr/ChromosomeRandom.cpp \
    src/nonltr/DetectorMaxima.cpp \
    src/nonltr/HMM.cpp \
    src/nonltr/LocationList.cpp \
    src/nonltr/LocationListCollection.cpp \
    src/nonltr/Scanner.cpp \
    src/nonltr/Scorer.cpp \
    src/nonltr/SketchMasker.cpp \
    src/nonltr/TableBuilder.cpp \
    src/nonltr/Trainer.cpp \
    rc_red_engine.cpp

RED_CORE_OBJS := $(RED_CORE_SRCS:.cpp=.o)
MAIN_OBJ      := rc_red_main.o

.PHONY: all clean

all: librc_red.a rabbit-red

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

librc_red.a: $(RED_CORE_OBJS)
	rm -f $@
	$(AR) rcs $@ $(RED_CORE_OBJS)

rabbit-red: $(MAIN_OBJ) librc_red.a
	$(CXX) $(CXXFLAGS) $(MAIN_OBJ) librc_red.a -o $@ $(LDFLAGS)

clean:
	rm -f $(RED_CORE_OBJS) $(MAIN_OBJ) librc_red.a rabbit-red
