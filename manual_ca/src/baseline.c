#include "runtime.h"

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  const char *mesh_path;
  int iterations;
  double network_latency_us;
  double network_bandwidth_GBps;
  int has_custom_latency;
  int has_custom_bandwidth;
} Options;

static void set_default_options(Options *opts) {
  opts->mesh_path = "../../../data/new_grid.dat";
  opts->iterations = 1000;
  opts->network_latency_us = -1.0;
  opts->network_bandwidth_GBps = -1.0;
  opts->has_custom_latency = 0;
  opts->has_custom_bandwidth = 0;
}

static void parse_args(int argc, char **argv, Options *opts) {
  set_default_options(opts);
  for (int i = 1; i < argc; ++i) {
    if (strcmp(argv[i], "--mesh") == 0 && i + 1 < argc) {
      opts->mesh_path = argv[++i];
    } else if (strcmp(argv[i], "--iters") == 0 && i + 1 < argc) {
      opts->iterations = atoi(argv[++i]);
    } else if (strcmp(argv[i], "--network-latency-us") == 0 && i + 1 < argc) {
      opts->network_latency_us = atof(argv[++i]);
      if (opts->network_latency_us < 0.0) opts->network_latency_us = 0.0;
      opts->has_custom_latency = 1;
    } else if (strcmp(argv[i], "--network-bandwidth-gbps") == 0 && i + 1 < argc) {
      opts->network_bandwidth_GBps = atof(argv[++i]);
      if (opts->network_bandwidth_GBps <= 0.0)
        opts->network_bandwidth_GBps = 0.1;
      opts->has_custom_bandwidth = 1;
    }
  }
}

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);

  int world_rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);

  Options opts;
  parse_args(argc, argv, &opts);

  if (opts.has_custom_latency || opts.has_custom_bandwidth) {
    double latency = opts.has_custom_latency
                         ? opts.network_latency_us
                         : runtime_network_latency_us();
    double bandwidth = opts.has_custom_bandwidth
                           ? opts.network_bandwidth_GBps
                           : runtime_network_bandwidth_GBps();
    runtime_network_set_params(latency, bandwidth);
  }
  runtime_network_reset_stats();

  Mesh mesh;
  if (mesh_load(opts.mesh_path, &mesh) != 0) {
    MPI_Abort(MPI_COMM_WORLD, 2);
  }

  Partition part;
  memset(&part, 0, sizeof(part));
  int halo_depth = airfoil_loop_chain_halo_depth();
  partition_build(&mesh, &part, MPI_COMM_WORLD, halo_depth);

  AirfoilState state;
  state_allocate(&part, &state);
  state_initialize_flow(&part, &state);

  double start = MPI_Wtime();

  for (int iter = 1; iter <= opts.iterations; ++iter) {
    kernel_save_soln(&part, state.q, state.qold);

    double local_rms = 0.0;

    for (int k = 0; k < 2; ++k) {
      halo_exchange(&part, NUM_VARS, state.q, HALO_PUSH, MPI_COMM_WORLD);
  
      kernel_adt_calc(&mesh, &part, 0, part.n_owned, state.q, state.adt);

      halo_exchange(&part, NUM_VARS, state.q, HALO_PUSH, MPI_COMM_WORLD);
      halo_exchange(&part, 1, state.adt, HALO_PUSH, MPI_COMM_WORLD);
  
      kernel_res_calc(&mesh, &part, state.q, state.adt, state.res);
  
      halo_exchange(&part, NUM_VARS, state.res, HALO_PULL_INC, MPI_COMM_WORLD);
  
      kernel_clear_halo_res(&part, state.res);

      halo_exchange(&part, NUM_VARS, state.q, HALO_PUSH, MPI_COMM_WORLD);
  
      kernel_bres_calc(&mesh, &part, state.q, state.adt, state.res);
      halo_exchange(&part, NUM_VARS, state.res, HALO_PULL_INC, MPI_COMM_WORLD);
      kernel_clear_halo_res(&part, state.res);

      local_rms = kernel_update(&part, state.qold, state.q, state.res, state.adt);
    }

    double global_rms = 0.0;
  runtime_network_apply_delay(sizeof(double));
  MPI_Allreduce(&local_rms, &global_rms, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    global_rms = sqrt(global_rms / mesh.ncell);

    if (world_rank == 0 && iter % 100 == 0) {
      printf("%4d  %12.5e\n", iter, global_rms);
    }
  }

  double elapsed = MPI_Wtime() - start;
  if (world_rank == 0) {
    printf("Baseline completed in %.3f seconds\n", elapsed);
  }

  double local_delay = runtime_network_total_delay();
  double local_bytes = (double)runtime_network_total_bytes();
  double local_msgs = (double)runtime_network_message_count();
  double total_delay = 0.0;
  double total_bytes = 0.0;
  double total_msgs = 0.0;
  MPI_Reduce(&local_delay, &total_delay, 1, MPI_DOUBLE, MPI_SUM, 0,
             MPI_COMM_WORLD);
  MPI_Reduce(&local_bytes, &total_bytes, 1, MPI_DOUBLE, MPI_SUM, 0,
             MPI_COMM_WORLD);
  MPI_Reduce(&local_msgs, &total_msgs, 1, MPI_DOUBLE, MPI_SUM, 0,
             MPI_COMM_WORLD);
  if (world_rank == 0) {
    double latency = runtime_network_latency_us();
    double bandwidth = runtime_network_bandwidth_GBps();
    printf(
        "Simulated network: latency %.3f us, bandwidth %.2f GB/s, %.0f msgs, %.2f MB, %.3f ms total delay\n",
        latency, bandwidth, total_msgs, total_bytes / (1024.0 * 1024.0),
        total_delay * 1e3);
  }

  state_free(&state);
  partition_free(&part);
  mesh_free(&mesh);

  MPI_Finalize();
  return 0;
}
