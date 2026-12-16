CC ?= gcc
CFLAGS ?= -O2 -std=c17 -Wall -Wextra -Werror -pthread
LIBS := -lm -pthread

.PHONY: all run disasm clean

all: topk_bench

topk_bench: topk_bench.c
	$(CC) $(CFLAGS) topk_bench.c -o $@ $(LIBS)

run: all
	./topk_bench

disasm: all
	objdump -d -M intel topk_bench > topk_bench.asm

clean:
	rm -f topk_bench *.asm *.o
