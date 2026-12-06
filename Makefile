# Top-level Makefile for rabbit-cactus (10x Drop-In Progressive Cactus Acceleration & HPC Suite)
ISA ?= native
CC  ?= gcc
CXX ?= g++

LASTZ_DIR := components/lastz
CHAL_DIR  := components/chal
CONS_DIR  := components/consolidated

CHAL_BINS := \
	rabbit-halAppendCactusSubtree \
	rabbit-halAppendSubtree \
	rabbit-halStats \
	rabbit-halSetMetadata \
	rabbit-hal2fasta \
	rabbit-hal2maf \
	chal2hal

.PHONY: all lastz chal consolidated dropin test clean

all: dropin

lastz:
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" rabbitlastz rabbitlastz-fill bench_1core
	mkdir -p bin
	cp -f $(LASTZ_DIR)/rabbitlastz bin/rabbitlastz
	cp -f $(LASTZ_DIR)/rabbitlastz-fill bin/rabbitlastz-fill

chal:
	$(MAKE) -C $(CHAL_DIR) CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	for b in $(CHAL_BINS); do cp -f $(CHAL_DIR)/$$b bin/$$b; done
	ln -sfn rabbit-hal2maf bin/chal2maf

consolidated:
	$(MAKE) -C $(CONS_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" all

dropin: lastz chal consolidated
	mkdir -p dropin
	ln -sfn ../bin/rabbitlastz dropin/lastz
	ln -sfn ../bin/rabbitlastz-fill dropin/alnfill
	ln -sfn ../bin/rabbit-halAppendCactusSubtree dropin/halAppendCactusSubtree
	ln -sfn ../bin/rabbit-halAppendSubtree dropin/halAppendSubtree
	ln -sfn ../bin/rabbit-halStats dropin/halStats
	ln -sfn ../bin/rabbit-halSetMetadata dropin/halSetMetadata
	ln -sfn ../bin/rabbit-hal2fasta dropin/hal2fasta
	ln -sfn ../bin/rabbit-hal2maf dropin/hal2maf
	ln -sfn ../bin/rabbit-consolidated dropin/cactus_consolidated

test: dropin
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" test
	@if [ -f tests/test_cactus_dropin_lastz.py ]; then python3 tests/test_cactus_dropin_lastz.py; fi
	@if [ -f tests/test_chal_dropin.py ]; then python3 tests/test_chal_dropin.py; fi
	@if [ -f tests/test_consolidated_dropin.py ]; then python3 tests/test_consolidated_dropin.py; fi

clean:
	$(MAKE) -C $(LASTZ_DIR) clean
	$(MAKE) -C $(CHAL_DIR) clean
	$(MAKE) -C $(CONS_DIR) clean
	rm -rf bin/* dropin/*
