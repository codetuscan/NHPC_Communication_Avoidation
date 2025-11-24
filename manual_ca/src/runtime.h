#ifndef AIRFOIL_RUNTIME_H
#define AIRFOIL_RUNTIME_H

#include <mpi.h>
#include <stddef.h>

#define NUM_VARS 4

typedef struct {
  int nnode;
  int ncell;
  int nedge;
  int nbedge;
  double *x;      /* 2 * nnode */
  int *cell;      /* 4 * ncell */
  int *edge;      /* 2 * nedge */
  int *ecell;     /* 2 * nedge */
  int *bedge;     /* 2 * nbedge */
  int *becell;    /* 1 * nbedge */
  int *bound;     /* 1 * nbedge */
} Mesh;

typedef struct {
  int rank;
  int send_count;      /* owned cells to send to neighbor */
  int recv_count;      /* halo cells to receive from neighbor */
  int *send_indices;   /* local indices */
  int *recv_indices;   /* local indices */
  double *send_buffer;
  double *recv_buffer;
  int send_capacity;   /* doubles */
  int recv_capacity;   /* doubles */
} NeighborPlan;

typedef struct {
  int world_rank;
  int world_size;
  int n_owned;
  int n_halo;
  int n_local_total;
  int halo_depth;
  int *owned_cells;           /* global ids */
  int *halo_cells;            /* global ids */
  int *local2global;          /* size n_local_total */
  int *global2local;          /* size mesh->ncell */
  int *cell_owner;            /* size mesh->ncell */
  int *edge_owner;            /* size mesh->nedge */
  int *bedge_owner;           /* size mesh->nbedge */
  int *local_edges;           /* global ids */
  int local_edge_count;
  int *local_bedges;          /* global ids */
  int local_bedge_count;
  NeighborPlan *neighbors;
  int num_neighbors;
} Partition;

typedef enum {
  HALO_PUSH = 0,   /* owners -> halos (overwrite) */
  HALO_PULL_INC = 1 /* halos -> owners (add) */
} HaloMode;

typedef struct {
  double *q;
  double *qold;
  double *adt;
  double *res;
} AirfoilState;

/* mesh_io.c */
int mesh_load(const char *path, Mesh *mesh);
void mesh_free(Mesh *mesh);

/* partition.c */
int partition_build(const Mesh *mesh, Partition *part, MPI_Comm comm,
                    int halo_depth);
void partition_free(Partition *part);

/* state.c */
int state_allocate(const Partition *part, AirfoilState *state);
void state_free(AirfoilState *state);
void state_initialize_flow(const Partition *part, AirfoilState *state);

/* halo.c */
int halo_exchange(Partition *part, int tuple, double *field,
                  HaloMode mode, MPI_Comm comm);

/* runtime_config.c */
void runtime_network_set_params(double latency_us, double bandwidth_GBps);
double runtime_network_latency_us(void);
double runtime_network_bandwidth_GBps(void);
void runtime_network_reset_stats(void);
void runtime_network_apply_delay(size_t bytes);
double runtime_network_total_delay(void);
size_t runtime_network_total_bytes(void);
size_t runtime_network_message_count(void);

/* kernels.c */
void kernel_save_soln(const Partition *part, double *q, double *qold);
void kernel_adt_calc(const Mesh *mesh, const Partition *part,
                     int start, int end, double *q, double *adt);
void kernel_res_calc(const Mesh *mesh, const Partition *part,
                     double *q, double *adt, double *res);
void kernel_bres_calc(const Mesh *mesh, const Partition *part,
                      double *q, double *adt, double *res);
double kernel_update(const Partition *part, double *qold,
                     double *q, double *res, double *adt);
void kernel_reset_residual(const Partition *part, double *res);
void kernel_clear_halo_res(const Partition *part, double *res);

/* loop_chain.c */
int airfoil_loop_chain_halo_depth(void);

#endif /* AIRFOIL_RUNTIME_H */
