#include "runtime.h"

#include <stdlib.h>
#include <string.h>

static void ensure_capacity(double **buffer, int *capacity, int needed) {
  if (needed <= *capacity) return;
  *buffer = (double *)realloc(*buffer, sizeof(double) * needed);
  *capacity = needed;
}

int halo_exchange(Partition *part, int tuple, double *field,
                  HaloMode mode, MPI_Comm comm) {
  if (part->num_neighbors == 0) return 0;

  int max_requests = part->num_neighbors * 2;
  MPI_Request *requests = (MPI_Request *)malloc(sizeof(MPI_Request) * max_requests);
  int req_index = 0;
  int tag = (mode == HALO_PUSH) ? 100 : 200;

  for (int n = 0; n < part->num_neighbors; ++n) {
    const NeighborPlan *nb = &part->neighbors[n];
    int send_cells = (mode == HALO_PUSH) ? nb->send_count : nb->recv_count;
    int recv_cells = (mode == HALO_PUSH) ? nb->recv_count : nb->send_count;
    int send_items = send_cells * tuple;
    int recv_items = recv_cells * tuple;

    if (send_items > 0)
      ensure_capacity(&part->neighbors[n].send_buffer,
                      &part->neighbors[n].send_capacity, send_items);
    if (recv_items > 0)
      ensure_capacity(&part->neighbors[n].recv_buffer,
                      &part->neighbors[n].recv_capacity, recv_items);

    double *sendbuf = part->neighbors[n].send_buffer;
    double *recvbuf = part->neighbors[n].recv_buffer;

    if (send_cells > 0) {
      const int *indices = (mode == HALO_PUSH) ? nb->send_indices : nb->recv_indices;
      int pos = 0;
      for (int i = 0; i < send_cells; ++i) {
        int idx = indices[i];
        memcpy(&sendbuf[pos], &field[idx * tuple], sizeof(double) * tuple);
        pos += tuple;
      }
    }

        size_t recv_bytes = (size_t)recv_items * sizeof(double);
        size_t send_bytes = (size_t)send_items * sizeof(double);
        runtime_network_apply_delay(recv_bytes);
        MPI_Irecv(recvbuf, recv_items, MPI_DOUBLE, nb->rank, tag, comm,
                  &requests[req_index++]);
        runtime_network_apply_delay(send_bytes);
        MPI_Isend(sendbuf, send_items, MPI_DOUBLE, nb->rank, tag, comm,
                  &requests[req_index++]);
  }
  MPI_Waitall(req_index, requests, MPI_STATUSES_IGNORE);
  free(requests);

  for (int n = 0; n < part->num_neighbors; ++n) {
    NeighborPlan *nb = &part->neighbors[n];
    int recv_cells = (mode == HALO_PUSH) ? nb->recv_count : nb->send_count;
    int pos = 0;
    double *recvbuf = nb->recv_buffer;
    if (recv_cells == 0) continue;
    if (mode == HALO_PUSH) {
      for (int i = 0; i < recv_cells; ++i) {
        int idx = nb->recv_indices[i];
        memcpy(&field[idx * tuple], &recvbuf[pos], sizeof(double) * tuple);
        pos += tuple;
      }
    } else { /* HALO_PULL_INC */
      for (int i = 0; i < recv_cells; ++i) {
        int idx = nb->send_indices[i];
        for (int m = 0; m < tuple; ++m) {
          field[idx * tuple + m] += recvbuf[pos++];
        }
      }
    }
  }

  return 0;
}
