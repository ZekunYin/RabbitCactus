# Top-level Makefile for rabbit-cactus (Progressive Cactus Acceleration & MPI Suite)
ISA ?= native
CC  ?= gcc
CXX ?= g++
MPICXX ?= mpicxx

ZSTD_DIR    := deps/zstd
DEFLATE_DIR := deps/libdeflate
LASTZ_DIR   := components/lastz
RED_DIR     := components/red
CONS_DIR    := components/consolidated
PAFFY_DIR   := components/paffy
CHAL_DIR    := components/chal
ENGINE_DIR  := components/engine

CHAL_BINS := \
	rabbit-halAppendCactusSubtree \
	rabbit-halAppendSubtree \
	rabbit-halStats \
	rabbit-halSetMetadata \
	rabbit-hal2fasta \
	rabbit-hal2maf \
	rabbit-taffy \
	rabbit-cactus-hal2maf \
	chal2hal

.PHONY: all deps lastz red consolidated paffy chal engine mpi dropin test clean

all: dropin

deps:
	$(MAKE) -C $(ZSTD_DIR) CC="$(CC)" ISA="$(ISA)" all
	$(MAKE) -C $(DEFLATE_DIR) CC="$(CC)" ISA="$(ISA)" all

lastz:
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" librc_lastz.a rabbitlastz rabbitlastz-fill bench_1core
	mkdir -p bin
	cp -f $(LASTZ_DIR)/rabbitlastz bin/rabbitlastz
	cp -f $(LASTZ_DIR)/rabbitlastz-fill bin/rabbitlastz-fill

red:
	$(MAKE) -C $(RED_DIR) CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	cp -f $(RED_DIR)/rabbit-red bin/rabbit-red

consolidated:
	$(MAKE) -C $(CONS_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" all

paffy: consolidated
	$(MAKE) -C $(PAFFY_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	cp -f $(PAFFY_DIR)/rabbit-paffy bin/rabbit-paffy
	cp -f $(PAFFY_DIR)/rabbit-faffy bin/rabbit-faffy

chal: deps consolidated
	$(MAKE) -C $(CHAL_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	for b in $(CHAL_BINS); do cp -f $(CHAL_DIR)/$$b bin/$$b; done
	ln -sfn rabbit-hal2maf bin/chal2maf

engine: deps lastz red consolidated paffy chal
	$(MAKE) -C $(ENGINE_DIR) CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	cp -f $(ENGINE_DIR)/rabbit-cactus bin/rabbit-cactus

mpi: dropin
	$(MAKE) -C $(ENGINE_DIR) CXX="$(CXX)" MPICXX="$(MPICXX)" ISA="$(ISA)" mpi
	mkdir -p bin
	cp -f $(ENGINE_DIR)/rabbit-cactus-mpi bin/rabbit-cactus-mpi
	cp -f $(ENGINE_DIR)/rabbit-cactus-hal2maf-mpi bin/rabbit-cactus-hal2maf-mpi

dropin: lastz red consolidated paffy chal engine
	mkdir -p dropin
	ln -sfn ../bin/rabbit-cactus dropin/cactus
	ln -sfn ../bin/rabbitlastz dropin/lastz
	ln -sfn ../bin/rabbitlastz-fill dropin/alnfill
	ln -sfn ../bin/rabbit-red dropin/Red
	ln -sfn ../bin/rabbit-paffy dropin/paffy
	ln -sfn ../bin/rabbit-faffy dropin/faffy
	ln -sfn ../bin/rabbit-consolidated dropin/cactus_consolidated
	ln -sfn ../bin/rabbit-halAppendCactusSubtree dropin/halAppendCactusSubtree
	ln -sfn ../bin/rabbit-halAppendSubtree dropin/halAppendSubtree
	ln -sfn ../bin/rabbit-halStats dropin/halStats
	ln -sfn ../bin/rabbit-halSetMetadata dropin/halSetMetadata
	ln -sfn ../bin/rabbit-hal2fasta dropin/hal2fasta
	ln -sfn ../bin/rabbit-hal2maf dropin/hal2maf
	ln -sfn ../bin/rabbit-taffy dropin/taffy
	ln -sfn ../bin/rabbit-cactus-hal2maf dropin/cactus-hal2maf
	ln -sfn ../bin/chal2hal dropin/chal2hal

test: dropin
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" test
	@if [ -f tests/test_cactus_dropin_lastz.py ]; then python3 tests/test_cactus_dropin_lastz.py; fi
	@if [ -f tests/test_chal_dropin.py ]; then python3 tests/test_chal_dropin.py; fi
	@if [ -f tests/test_consolidated_dropin.py ]; then python3 tests/test_consolidated_dropin.py; fi
	@if [ -f tests/test_m2b_operators.py ]; then python3 tests/test_m2b_operators.py; fi
	@if [ -f tests/test_engine_progressive.py ]; then python3 tests/test_engine_progressive.py; fi
	@if [ -f tests/test_mpi_scaling.py ] && [ -x bin/rabbit-cactus-mpi ]; then python3 tests/test_mpi_scaling.py; fi

clean:
	$(MAKE) -C $(ZSTD_DIR) clean
	$(MAKE) -C $(DEFLATE_DIR) clean
	$(MAKE) -C $(LASTZ_DIR) clean
	$(MAKE) -C $(RED_DIR) clean
	$(MAKE) -C $(PAFFY_DIR) clean
	$(MAKE) -C $(CHAL_DIR) clean
	$(MAKE) -C $(ENGINE_DIR) clean
	$(MAKE) -C $(CONS_DIR) clean
	rm -rf bin/* dropin/*
