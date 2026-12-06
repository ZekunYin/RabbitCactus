CC ?= gcc
ISA ?= native
ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mbmi2 -mpopcnt
else
    ISA_FLAGS := -march=native
endif

CFLAGS ?= -O3 $(ISA_FLAGS) -DNDEBUG -fPIC -I. -Ilib -w
AR ?= ar

SRCS := \
    lib/adler32.c \
    lib/crc32.c \
    lib/deflate_compress.c \
    lib/deflate_decompress.c \
    lib/gzip_compress.c \
    lib/gzip_decompress.c \
    lib/utils.c \
    lib/zlib_compress.c \
    lib/zlib_decompress.c \
    $(wildcard lib/x86/*.c) \
    $(wildcard lib/arm/*.c)

OBJS := $(SRCS:.c=.o)

.PHONY: all clean

all: libdeflate.a

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

libdeflate.a: $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)

clean:
	rm -f $(OBJS) libdeflate.a
