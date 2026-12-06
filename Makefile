# Top-level Makefile for rabbit-cactus (10x Drop-In Progressive Cactus Acceleration & HPC Suite)
ISA ?= native
CC  ?= gcc

LASTZ_DIR := components/lastz

.PHONY: all lastz dropin test clean

all: dropin

lastz:
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" rabbitlastz rabbitlastz-fill bench_1core
	mkdir -p bin
	cp -f $(LASTZ_DIR)/rabbitlastz bin/rabbitlastz
	cp -f $(LASTZ_DIR)/rabbitlastz-fill bin/rabbitlastz-fill

dropin: lastz
	mkdir -p dropin
	ln -sfn ../bin/rabbitlastz dropin/lastz
	ln -sfn ../bin/rabbitlastz-fill dropin/alnfill

test: dropin
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" test
	@if [ -f tests/test_cactus_dropin_lastz.py ]; then python3 tests/test_cactus_dropin_lastz.py; fi

clean:
	$(MAKE) -C $(LASTZ_DIR) clean
	rm -rf bin/* dropin/*
