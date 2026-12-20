CC ?= cc
CFLAGS = -O2 -std=c17 -Wall -Wextra -Werror -pthread
LDFLAGS = -lm -pthread

all: sr_bench

sr_q16_tu.o: sr_q16_tu.c sr_q16.h sr_q16_lut.h
	$(CC) $(CFLAGS) -c sr_q16_tu.c -o sr_q16_tu.o

sr_bench: sr_bench.c sr_q16_tu.o sr_q16.h sr_q16_lut.h
	$(CC) $(CFLAGS) sr_bench.c sr_q16_tu.o -o sr_bench $(LDFLAGS)

run: sr_bench
	./sr_bench

disasm: sr_q16_tu.o
	objdump -d -M intel sr_q16_tu.o > sr_q16_tu_gcc.asm

prove:
	python3 verify_sr_z3.py

test: all disasm run

clean:
	rm -f sr_bench sr_bench.exe sr_bench.obj sr_q16_tu.o sr_q16_tu.obj sr_q16_tu_gcc.asm sr_q16_tu_msvc.asm sr_bench_gcc.asm sr_bench_msvc.asm

.PHONY: all run disasm prove test clean
