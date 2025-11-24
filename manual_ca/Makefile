MPICC ?= mpicc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra -Werror -Isrc
LDFLAGS ?= -lm

COMMON_SRCS = mesh_io.c partition.c state.c halo.c kernels.c loop_chain.c runtime_config.c
COMMON_OBJS = $(COMMON_SRCS:%.c=%.o)

TARGETS = baseline optimized_ca

all: $(TARGETS)

baseline: baseline.o $(COMMON_OBJS)
	$(MPICC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

optimized_ca: optimized_ca.o $(COMMON_OBJS)
	$(MPICC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

%.o: src/%.c
	$(MPICC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o $(TARGETS)

.PHONY: all clean
