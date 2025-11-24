# Communication-Avoiding Airfoil Simulation

MPI-based parallel airfoil solver with communication-avoiding optimizations.

## Build

```bash
make
```

## Run

**Optimized (Communication-Avoiding):**
```bash
mpirun -np 4 ./optimized_ca --iters 1000 --mesh ../data/new_grid.dat --network-latency-us 0 --network-bandwidth-gbps 0.1
```

**Baseline:**
```bash
mpirun -np 4 ./baseline --iters 1000 --mesh ../data/new_grid.dat --network-latency-us 0 --network-bandwidth-gbps 0.1
```

## Options

- `--iters`: Number of iterations
- `--mesh`: Path to mesh data file
- `--network-latency-us`: Simulated network latency (microseconds)
- `--network-bandwidth-gbps`: Simulated network bandwidth (Gbps)

## Clean

```bash
make clean
```
