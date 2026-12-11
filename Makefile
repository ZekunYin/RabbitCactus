# Top-level Makefile for rabbit-cactus (Progressive Cactus Acceleration & MPI Suite)
ISA ?= native
ifeq ($(origin CC),default)
  ifneq ($(wildcard /opt/rh/gcc-toolset-14/root/usr/bin/gcc),)
    CC := /opt/rh/gcc-toolset-14/root/usr/bin/gcc
  else
    CC := gcc
  endif
endif
ifeq ($(origin CXX),default)
  ifneq ($(wildcard /opt/rh/gcc-toolset-14/root/usr/bin/g++),)
    CXX := /opt/rh/gcc-toolset-14/root/usr/bin/g++
  else
    CXX := g++
  endif
endif
MPICXX ?= mpicxx
EXTRA_CFLAGS   ?=
EXTRA_CXXFLAGS ?=
EXTRA_LDFLAGS  ?=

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

.PHONY: all deps lastz red consolidated paffy chal engine mpi dropin pgo test clean

all: dropin

deps:
	$(MAKE) -C $(ZSTD_DIR) CC="$(CC)" ISA="$(ISA)" all
	$(MAKE) -C $(DEFLATE_DIR) CC="$(CC)" ISA="$(ISA)" all

lastz:
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" EXTRA_CFLAGS="$(EXTRA_CFLAGS)" EXTRA_LDFLAGS="$(EXTRA_LDFLAGS)" librc_lastz.a rabbitlastz rabbitlastz-fill bench_1core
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
	$(MAKE) -C $(PAFFY_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" EXTRA_CFLAGS="$(EXTRA_CFLAGS)" EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS)" EXTRA_LDFLAGS="$(EXTRA_LDFLAGS)" all
	mkdir -p bin
	cp -f $(PAFFY_DIR)/rabbit-paffy bin/rabbit-paffy
	cp -f $(PAFFY_DIR)/rabbit-faffy bin/rabbit-faffy

chal: deps consolidated
	$(MAKE) -C $(CHAL_DIR) CC="$(CC)" CXX="$(CXX)" ISA="$(ISA)" all
	mkdir -p bin
	for b in $(CHAL_BINS); do cp -f $(CHAL_DIR)/$$b bin/$$b; done
	ln -sfn rabbit-hal2maf bin/chal2maf

engine: deps lastz red consolidated paffy chal
	$(MAKE) -C $(ENGINE_DIR) CXX="$(CXX)" ISA="$(ISA)" EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS)" EXTRA_LDFLAGS="$(EXTRA_LDFLAGS)" all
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

PGO_DIR ?= $(abspath .pgo_profile)

pgo: deps red consolidated chal
	rm -rf "$(PGO_DIR)" && mkdir -p "$(PGO_DIR)"
	$(MAKE) -C $(LASTZ_DIR) clean
	$(MAKE) -C $(PAFFY_DIR) clean
	$(MAKE) -C $(ENGINE_DIR) clean
	$(MAKE) dropin EXTRA_CFLAGS="-fprofile-generate=$(PGO_DIR) -fprofile-update=atomic" EXTRA_CXXFLAGS="-fprofile-generate=$(PGO_DIR) -fprofile-update=atomic" EXTRA_LDFLAGS="-fprofile-generate=$(PGO_DIR)"
	python3 tests/test_cactus_dropin_lastz.py
	RC_ENABLE_SMT=1 RC_WORKERS_PER_SOCKET=2 python3 tests/test_engine_progressive.py
	if [ -f "$$HOME/workspace/rabbit-cactus-fixtures/v6_microbench/READY" ]; then \
		FIX="$$HOME/workspace/rabbit-cactus-fixtures/v6_microbench"; \
		PGO_ARGS="--format=paf:wfmash --step=48 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000 -t 2"; \
		RABBITLASTZ_SHM_CACHE=0 bin/rabbitlastz "$$FIX/galGal6_0.fa[multiple][nameparse=darkspace]" "$$FIX/cotJap2_0.fa[nameparse=darkspace]" $$PGO_ARGS > /dev/null; \
		RABBITLASTZ_SHM_CACHE=0 bin/rabbitlastz "$$FIX/aquChr2_3.fa[multiple][nameparse=darkspace]" "$$FIX/Anc3_5.fa[nameparse=darkspace]" $$PGO_ARGS > /dev/null; \
		RABBITLASTZ_SHM_CACHE=0 bin/rabbitlastz "$$FIX/aquChr2_3.fa[multiple][nameparse=darkspace]" "$$FIX/galGal6_0_trim_queries.fa[nameparse=darkspace]" $$PGO_ARGS > /dev/null; \
		RABBITLASTZ_SHM_CACHE=0 bin/rabbitlastz "$$FIX/galGal6_9.fa[multiple][nameparse=darkspace]" --self $$PGO_ARGS > /dev/null; \
	fi
	$(MAKE) -C $(LASTZ_DIR) clean
	$(MAKE) -C $(PAFFY_DIR) clean
	$(MAKE) -C $(ENGINE_DIR) clean
	$(MAKE) dropin EXTRA_CFLAGS="-fprofile-use=$(PGO_DIR) -fprofile-correction -fno-reorder-blocks-and-partition -Wno-missing-profile" EXTRA_CXXFLAGS="-fprofile-use=$(PGO_DIR) -fprofile-correction -fno-reorder-blocks-and-partition -Wno-missing-profile" EXTRA_LDFLAGS="-fprofile-use=$(PGO_DIR) -fprofile-correction -fno-reorder-blocks-and-partition"
	rm -rf "$(PGO_DIR)"

test: dropin
	$(MAKE) -C $(LASTZ_DIR) CC="$(CC)" ISA="$(ISA)" test
	@if [ -f tests/test_lastz_l1_l2_equiv.py ]; then python3 tests/test_lastz_l1_l2_equiv.py; fi
	@if [ -f tests/test_cactus_dropin_lastz.py ]; then python3 tests/test_cactus_dropin_lastz.py; fi
	@if [ -f tests/test_chal_dropin.py ]; then python3 tests/test_chal_dropin.py; fi
	@if [ -f tests/test_consolidated_dropin.py ]; then python3 tests/test_consolidated_dropin.py; fi
	@if [ -f tests/test_m2b_operators.py ]; then CC="$(CC)" CXX="$(CXX)" python3 tests/test_m2b_operators.py; fi
	@if [ -f tests/test_engine_progressive.py ]; then python3 tests/test_engine_progressive.py; fi
	@if [ -f tests/test_mpi_scaling.py ] && [ -x bin/rabbit-cactus-mpi ]; then python3 tests/test_mpi_scaling.py; fi
	@if [ -f tests/test_b10k_scalability.py ]; then CXX="$(CXX)" python3 tests/test_b10k_scalability.py; fi

clean:
	$(MAKE) -C $(ZSTD_DIR) clean
	$(MAKE) -C $(DEFLATE_DIR) clean
	$(MAKE) -C $(LASTZ_DIR) clean
	$(MAKE) -C $(RED_DIR) clean
	$(MAKE) -C $(PAFFY_DIR) clean
	$(MAKE) -C $(CHAL_DIR) clean
	$(MAKE) -C $(ENGINE_DIR) clean
	$(MAKE) -C $(CONS_DIR) clean
	rm -rf bin/* dropin/* "$(PGO_DIR)"
