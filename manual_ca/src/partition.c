#include "runtime.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  int *data;
  int size;
  int capacity;
} IntList;

static void list_init(IntList *list) {
  list->data = NULL;
  list->size = 0;
  list->capacity = 0;
}

static void list_free(IntList *list) {
  free(list->data);
  list->data = NULL;
  list->size = list->capacity = 0;
}

static void list_reserve(IntList *list, int needed) {
  if (list->capacity >= needed) return;
  int new_cap = list->capacity ? list->capacity : 4;
  while (new_cap < needed) new_cap *= 2;
  list->data = (int *)realloc(list->data, sizeof(int) * new_cap);
  list->capacity = new_cap;
}

static void list_push_back(IntList *list, int value) {
  list_reserve(list, list->size + 1);
  list->data[list->size++] = value;
}

static int list_contains(const IntList *list, int value) {
  for (int i = 0; i < list->size; ++i) {
    if (list->data[i] == value) return 1;
  }
  return 0;
}

static void list_push_unique(IntList *list, int value) {
  if (!list_contains(list, value)) {
    list_push_back(list, value);
  }
}

static IntList *build_cell_neighbors(const Mesh *mesh) {
  IntList *neighbors = (IntList *)malloc(sizeof(IntList) * mesh->ncell);
  if (!neighbors) return NULL;
  for (int c = 0; c < mesh->ncell; ++c) {
    list_init(&neighbors[c]);
  }

  for (int e = 0; e < mesh->nedge; ++e) {
    int c0 = mesh->ecell[2 * e + 0];
    int c1 = mesh->ecell[2 * e + 1];
    if (c0 < 0 || c1 < 0) continue;
    list_push_unique(&neighbors[c0], c1);
    list_push_unique(&neighbors[c1], c0);
  }

  return neighbors;
}

static void free_cell_neighbors(IntList *neighbors, int ncell) {
  if (!neighbors) return;
  for (int c = 0; c < ncell; ++c) {
    list_free(&neighbors[c]);
  }
  free(neighbors);
}

static void compute_halo_layers(const Mesh *mesh, Partition *part,
                                MPI_Comm comm, int halo_depth,
                                IntList *recv_lists,
                                IntList *halo_candidates) {
  IntList *neighbors = build_cell_neighbors(mesh);
  if (!neighbors) {
    fprintf(stderr, "Failed to build cell neighbor lists\n");
    MPI_Abort(comm, 3);
  }

  char *visited = (char *)calloc(mesh->ncell, sizeof(char));
  IntList current;
  list_init(&current);
  for (int i = 0; i < part->n_owned; ++i) {
    int gid = part->owned_cells[i];
    visited[gid] = 1;
    list_push_back(&current, gid);
  }

  for (int depth = 0; depth < halo_depth; ++depth) {
    IntList next;
    list_init(&next);
    for (int idx = 0; idx < current.size; ++idx) {
      int cell = current.data[idx];
      IntList *nb = &neighbors[cell];
      for (int n = 0; n < nb->size; ++n) {
        int neigh = nb->data[n];
        if (neigh < 0 || visited[neigh]) continue;
        visited[neigh] = 1;
        if (part->cell_owner[neigh] == part->world_rank) {
          list_push_back(&next, neigh);
          continue;
        }
        list_push_back(halo_candidates, neigh);
        list_push_back(&next, neigh);
        int owner = part->cell_owner[neigh];
        if (owner != part->world_rank) {
          list_push_unique(&recv_lists[owner], neigh);
        }
      }
    }
    list_free(&current);
    current = next;
  }

  list_free(&current);
  free(visited);
  free_cell_neighbors(neighbors, mesh->ncell);
}

static int owner_for_cell(int gid, int ncell, int world_size) {
  if (world_size == 1) return 0;
  int base = ncell / world_size;
  int rem = ncell % world_size;
  int threshold = (base + 1) * rem;
  if (gid < threshold) {
    int span = base + 1;
    return span ? gid / span : gid;
  }
  int span = base ? base : 1;
  return rem + (gid - threshold) / span;
}

static void assign_owned_cells(const Mesh *mesh, Partition *part) {
  IntList owned;
  list_init(&owned);

  for (int c = 0; c < mesh->ncell; ++c) {
    if (part->cell_owner[c] == part->world_rank) {
      list_push_back(&owned, c);
    }
  }

  part->n_owned = owned.size;
  part->owned_cells = (int *)malloc(sizeof(int) * part->n_owned);
  memcpy(part->owned_cells, owned.data, sizeof(int) * part->n_owned);
  list_free(&owned);
}

static void assign_local_edges(const Mesh *mesh, Partition *part) {
  IntList edges;
  list_init(&edges);

  for (int e = 0; e < mesh->nedge; ++e) {
    int c0 = mesh->ecell[2 * e + 0];
    int c1 = mesh->ecell[2 * e + 1];
    int owner = -1;
    if (c0 >= 0) owner = part->cell_owner[c0];
    else if (c1 >= 0) owner = part->cell_owner[c1];
    if (owner < 0) owner = 0;
    part->edge_owner[e] = owner;
    if (owner == part->world_rank) {
      list_push_back(&edges, e);
    }
  }

  part->local_edge_count = edges.size;
  part->local_edges = (int *)malloc(sizeof(int) * edges.size);
  memcpy(part->local_edges, edges.data, sizeof(int) * edges.size);
  list_free(&edges);
}

static void assign_local_bedges(const Mesh *mesh, Partition *part) {
  IntList bedges;
  list_init(&bedges);

  for (int b = 0; b < mesh->nbedge; ++b) {
    int cell = mesh->becell[b];
    int owner = part->cell_owner[cell];
    part->bedge_owner[b] = owner;
    if (owner == part->world_rank) {
      list_push_back(&bedges, b);
    }
  }

  part->local_bedge_count = bedges.size;
  part->local_bedges = (int *)malloc(sizeof(int) * bedges.size);
  memcpy(part->local_bedges, bedges.data, sizeof(int) * bedges.size);
  list_free(&bedges);
}

int partition_build(const Mesh *mesh, Partition *part, MPI_Comm comm,
                    int halo_depth) {
  MPI_Comm_rank(comm, &part->world_rank);
  MPI_Comm_size(comm, &part->world_size);
  part->halo_depth = halo_depth;

  part->cell_owner = (int *)malloc(sizeof(int) * mesh->ncell);
  part->edge_owner = (int *)malloc(sizeof(int) * mesh->nedge);
  part->bedge_owner = (int *)malloc(sizeof(int) * mesh->nbedge);

  for (int c = 0; c < mesh->ncell; ++c) {
    part->cell_owner[c] = owner_for_cell(c, mesh->ncell, part->world_size);
  }

  assign_owned_cells(mesh, part);

  part->global2local = (int *)malloc(sizeof(int) * mesh->ncell);
  for (int i = 0; i < mesh->ncell; ++i) part->global2local[i] = -1;

  for (int i = 0; i < part->n_owned; ++i) {
    int gid = part->owned_cells[i];
    part->global2local[gid] = i;
  }

  assign_local_edges(mesh, part);
  assign_local_bedges(mesh, part);

  IntList halo_candidates;
  list_init(&halo_candidates);

  IntList *recv_lists =
      (IntList *)malloc(sizeof(IntList) * part->world_size);
  for (int r = 0; r < part->world_size; ++r) {
    list_init(&recv_lists[r]);
  }

  compute_halo_layers(mesh, part, comm, halo_depth, recv_lists,
                      &halo_candidates);

  part->n_halo = halo_candidates.size;
  part->n_local_total = part->n_owned + part->n_halo;
  part->halo_cells = (int *)malloc(sizeof(int) * part->n_halo);
  memcpy(part->halo_cells, halo_candidates.data,
         sizeof(int) * part->n_halo);
  list_free(&halo_candidates);

  part->local2global = (int *)malloc(sizeof(int) * part->n_local_total);
  for (int i = 0; i < part->n_owned; ++i) {
    part->local2global[i] = part->owned_cells[i];
  }
  for (int i = 0; i < part->n_halo; ++i) {
    int gid = part->halo_cells[i];
    int lid = part->n_owned + i;
    part->local2global[lid] = gid;
    part->global2local[gid] = lid;
  }

  IntList *send_lists =
      (IntList *)malloc(sizeof(IntList) * part->world_size);
  for (int r = 0; r < part->world_size; ++r) {
    list_init(&send_lists[r]);
  }

  size_t world_sz = part->world_size > 0 ? (size_t)part->world_size : 0;
  int *send_counts = (int *)calloc(world_sz, sizeof(int));
  int *recv_counts = (int *)calloc(world_sz, sizeof(int));
  for (int r = 0; r < part->world_size; ++r) {
    if (r == part->world_rank) continue;
    send_counts[r] = recv_lists[r].size;
  }

  size_t alltoall_bytes = (size_t)part->world_size * sizeof(int);
  runtime_network_apply_delay(alltoall_bytes);
  MPI_Alltoall(send_counts, 1, MPI_INT, recv_counts, 1, MPI_INT, comm);

  int total_send = 0, total_recv = 0;
  for (int r = 0; r < part->world_size; ++r) {
    total_send += send_counts[r];
    total_recv += recv_counts[r];
  }

  int *send_displs = (int *)calloc(world_sz, sizeof(int));
  int *recv_displs = (int *)calloc(world_sz, sizeof(int));
  for (int r = 1; r < part->world_size; ++r) {
    send_displs[r] = send_displs[r - 1] + send_counts[r - 1];
    recv_displs[r] = recv_displs[r - 1] + recv_counts[r - 1];
  }

  int *send_buf = (int *)malloc(sizeof(int) * (total_send > 0 ? total_send : 1));
  for (int r = 0; r < part->world_size; ++r) {
    if (send_counts[r] == 0) continue;
    memcpy(&send_buf[send_displs[r]], recv_lists[r].data,
           sizeof(int) * send_counts[r]);
  }

  int *recv_buf = (int *)malloc(sizeof(int) * (total_recv > 0 ? total_recv : 1));

  size_t alltoallv_bytes =
      ((size_t)(total_send > 0 ? total_send : 0) +
       (size_t)(total_recv > 0 ? total_recv : 0)) * sizeof(int);
  runtime_network_apply_delay(alltoallv_bytes);
  MPI_Alltoallv(send_buf, send_counts, send_displs, MPI_INT, recv_buf,
                recv_counts, recv_displs, MPI_INT, comm);

  for (int r = 0; r < part->world_size; ++r) {
    if (r == part->world_rank) continue;
    int count = recv_counts[r];
    int offset = recv_displs[r];
    for (int i = 0; i < count; ++i) {
      int gid = recv_buf[offset + i];
      if (part->cell_owner[gid] != part->world_rank) continue;
      int lid = part->global2local[gid];
      list_push_unique(&send_lists[r], lid);
    }
  }

  for (int r = 0; r < part->world_size; ++r) {
    if (r == part->world_rank) continue;
    for (int i = 0; i < recv_lists[r].size; ++i) {
      int gid = recv_lists[r].data[i];
      recv_lists[r].data[i] = part->global2local[gid];
    }
  }

  free(send_buf);
  free(recv_buf);
  free(send_counts);
  free(recv_counts);
  free(send_displs);
  free(recv_displs);

  int neighbor_count = 0;
  for (int r = 0; r < part->world_size; ++r) {
    if (r == part->world_rank) continue;
    if (send_lists[r].size > 0 || recv_lists[r].size > 0) {
      if (r == part->world_rank) continue;
      neighbor_count++;
    }
  }

  part->num_neighbors = neighbor_count;
  part->neighbors = NULL;
  if (neighbor_count > 0) {
    part->neighbors = (NeighborPlan *)calloc(neighbor_count,
                                            sizeof(NeighborPlan));
    int idx = 0;
    for (int r = 0; r < part->world_size; ++r) {
      if (r == part->world_rank) continue;
      if (send_lists[r].size == 0 && recv_lists[r].size == 0) continue;
      NeighborPlan *nb = &part->neighbors[idx++];
      nb->rank = r;
      nb->send_count = send_lists[r].size;
      nb->recv_count = recv_lists[r].size;
      if (nb->send_count > 0) {
        nb->send_indices = (int *)malloc(sizeof(int) * nb->send_count);
        memcpy(nb->send_indices, send_lists[r].data,
               sizeof(int) * nb->send_count);
      }
      if (nb->recv_count > 0) {
        nb->recv_indices = (int *)malloc(sizeof(int) * nb->recv_count);
        memcpy(nb->recv_indices, recv_lists[r].data,
               sizeof(int) * nb->recv_count);
      }
      nb->send_buffer = NULL;
      nb->recv_buffer = NULL;
      nb->send_capacity = 0;
      nb->recv_capacity = 0;
    }
  }

  for (int r = 0; r < part->world_size; ++r) {
    list_free(&send_lists[r]);
    list_free(&recv_lists[r]);
  }
  free(send_lists);
  free(recv_lists);

  return 0;
}

void partition_free(Partition *part) {
  if (!part) return;
  free(part->cell_owner);
  free(part->edge_owner);
  free(part->bedge_owner);
  free(part->owned_cells);
  free(part->halo_cells);
  free(part->local2global);
  free(part->global2local);
  free(part->local_edges);
  free(part->local_bedges);
  if (part->neighbors) {
    for (int i = 0; i < part->num_neighbors; ++i) {
      free(part->neighbors[i].send_indices);
      free(part->neighbors[i].recv_indices);
      free(part->neighbors[i].send_buffer);
      free(part->neighbors[i].recv_buffer);
    }
    free(part->neighbors);
  }
  memset(part, 0, sizeof(*part));
}
