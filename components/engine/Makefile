CXX    ?= g++
MPICXX ?= mpicxx
ISA    ?= native
export OMPI_CXX := $(CXX)
export MPICH_CXX := $(CXX)

ifeq ($(ISA),native)
  ARCH_FLAGS := -march=native
else
  ARCH_FLAGS :=
endif

EXTRA_CXXFLAGS ?=
EXTRA_LDFLAGS  ?=

NVCC ?= $(shell if [ -x /usr/local/cuda/bin/nvcc ]; then echo /usr/local/cuda/bin/nvcc; elif command -v nvcc >/dev/null 2>&1; then command -v nvcc; fi)
ifneq ($(NVCC),)
  ENABLE_CUDA ?= 1
else
  ENABLE_CUDA ?= 0
endif
CUDA_LIBDIR ?= $(patsubst %/bin/nvcc,%/lib64,$(NVCC))
ifeq ($(wildcard $(CUDA_LIBDIR)/libcudart_static.a),)
  CUDA_LIBDIR := /usr/local/cuda/lib64
endif
ifeq ($(ENABLE_CUDA),1)
  CUDA_CXXFLAGS := -DRC_ENABLE_CUDA
  CUDA_LIBS     := -L$(CUDA_LIBDIR) -lcudart_static -ldl -lrt
else
  CUDA_CXXFLAGS :=
  CUDA_LIBS     :=
endif

CXXFLAGS ?= -O3 -std=c++20 $(ARCH_FLAGS) -fopenmp -fPIC -DNDEBUG -Wall -Wextra $(CUDA_CXXFLAGS) $(EXTRA_CXXFLAGS)

CONDA_ZLIB := $(wildcard $(HOME)/anaconda3/lib/libz.a)
ifneq ($(CONDA_ZLIB),)
  ZLIB_LIBS := $(CONDA_ZLIB)
  ZLIB_INC  := -I$(HOME)/anaconda3/include
else
  ZLIB_LIBS := -lz
  ZLIB_INC  :=
endif

INCLUDES := \
	-I../../include \
	-I../chal \
	-I../consolidated/deps/sonLib/C/inc \
	-I../consolidated/deps/abPOA/include \
	-I../chal/taffy/inc \
	-I../../deps/zstd \
	-I../../deps/libdeflate \
	$(ZLIB_INC)

SRCS := \
	rc_xml_config.cpp \
	rc_tree_planner.cpp \
	rc_preprocess.cpp \
	rc_dag_scheduler.cpp

OBJS := $(SRCS:.cpp=.o)

MPI_OBJS := \
	rc_mpi_transport.o \
	rc_zygote.o \
	rc_b10k_coord.o \
	rc_mpi_runner.o

CONS_LIBDIR := ../consolidated/build/lib
STATIC_LIBS := \
	librc_engine.a \
	../red/librc_red.a \
	../lastz/librc_lastz.a \
	../paffy/librc_paffy.a \
	../chal/librc_chal.a \
	$(CONS_LIBDIR)/stPaf.a \
	$(CONS_LIBDIR)/libabpoa.a \
	$(CONS_LIBDIR)/sonLib.a \
	../../deps/zstd/libzstd.a \
	../../deps/libdeflate/libdeflate.a

.PHONY: all mpi clean

all: librc_engine.a rabbit-cactus

mpi: all rabbit-cactus-mpi rabbit-cactus-hal2maf-mpi

ENGINE_HEADERS := $(wildcard *.h ../../include/*.h ../chal/*.h)

%.o: %.cpp $(ENGINE_HEADERS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

rc_mpi_transport.o: rc_mpi_transport.cpp $(ENGINE_HEADERS)
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

rc_zygote.o: rc_zygote.cpp $(ENGINE_HEADERS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

rc_b10k_coord.o: rc_b10k_coord.cpp $(ENGINE_HEADERS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

rc_mpi_runner.o: rc_mpi_runner.cpp $(ENGINE_HEADERS)
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

rc_cactus_mpi_main.o: rc_cactus_mpi_main.cpp $(ENGINE_HEADERS)
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

cactus_hal2maf_mpi_main.o: ../chal/cactus_hal2maf_mpi_main.cpp $(ENGINE_HEADERS)
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

librc_engine.a: $(OBJS)
	rm -f $@
	ar rcs $@ $(OBJS)

rabbit-cactus: rc_cactus_main.o $(STATIC_LIBS)
	$(CXX) $(CXXFLAGS) rc_cactus_main.o -Wl,--start-group $(STATIC_LIBS) -Wl,--end-group $(ZLIB_LIBS) $(CUDA_LIBS) -lpthread -lm -o $@ -fopenmp $(EXTRA_LDFLAGS)

rabbit-cactus-mpi: rc_cactus_mpi_main.o $(MPI_OBJS) $(STATIC_LIBS)
	$(MPICXX) $(CXXFLAGS) rc_cactus_mpi_main.o $(MPI_OBJS) -Wl,--start-group $(STATIC_LIBS) -Wl,--end-group $(ZLIB_LIBS) $(CUDA_LIBS) -lpthread -lm -o $@ -fopenmp

rabbit-cactus-hal2maf-mpi: cactus_hal2maf_mpi_main.o rc_mpi_transport.o
	$(MPICXX) $(CXXFLAGS) cactus_hal2maf_mpi_main.o rc_mpi_transport.o -Wl,--start-group ../chal/librc_chal.a $(CONS_LIBDIR)/libabpoa.a $(CONS_LIBDIR)/sonLib.a ../../deps/zstd/libzstd.a ../../deps/libdeflate/libdeflate.a -Wl,--end-group $(ZLIB_LIBS) -lpthread -lm -o $@ -fopenmp

clean:
	rm -f $(OBJS) $(MPI_OBJS) rc_cactus_main.o rc_cactus_mpi_main.o cactus_hal2maf_mpi_main.o librc_engine.a rabbit-cactus rabbit-cactus-mpi rabbit-cactus-hal2maf-mpi
