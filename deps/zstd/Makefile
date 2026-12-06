CC ?= gcc
ISA ?= native
ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mbmi2 -mpopcnt
else
    ISA_FLAGS := -march=native
endif

CFLAGS ?= -O3 $(ISA_FLAGS) -DZSTD_MULTITHREAD -pthread -DNDEBUG -fPIC -w
AR ?= ar

.PHONY: all clean

all: libzstd.a

zstd.o: zstd.c zstd.h zstd_errors.h
	$(CC) $(CFLAGS) -c zstd.c -o zstd.o

libzstd.a: zstd.o
	rm -f $@
	$(AR) rcs $@ zstd.o

clean:
	rm -f zstd.o libzstd.a
