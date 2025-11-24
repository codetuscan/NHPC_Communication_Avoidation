#include "runtime.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *checked_malloc(size_t bytes) {
  void *ptr = malloc(bytes);
  if (!ptr) {
    fprintf(stderr, "Allocation failed (%zu bytes)\n", bytes);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  return ptr;
}

int state_allocate(const Partition *part, AirfoilState *state) {
  memset(state, 0, sizeof(*state));
  state->q = (double *)checked_malloc(sizeof(double) * NUM_VARS * part->n_local_total);
  state->qold = (double *)checked_malloc(sizeof(double) * NUM_VARS * part->n_local_total);
  state->res = (double *)checked_malloc(sizeof(double) * NUM_VARS * part->n_local_total);
  state->adt = (double *)checked_malloc(sizeof(double) * part->n_local_total);
  return 0;
}

void state_initialize_flow(const Partition *part, AirfoilState *state) {
  /* Initial conditions identical to original code */
  const double gam = 1.4;
  const double mach = 0.4;
  const double p = 1.0;
  const double r = 1.0;
  const double u = sqrt(gam * p / r) * mach;
  const double e = p / (r * (gam - 1.0)) + 0.5 * u * u;
  const double qinf[NUM_VARS] = {r, r * u, 0.0, r * e};

  for (int cell = 0; cell < part->n_local_total; ++cell) {
    for (int m = 0; m < NUM_VARS; ++m) {
      state->q[NUM_VARS * cell + m] = qinf[m];
      state->res[NUM_VARS * cell + m] = 0.0;
      state->qold[NUM_VARS * cell + m] = qinf[m];
    }
    state->adt[cell] = 0.0;
  }
}

void state_free(AirfoilState *state) {
  if (!state) return;
  free(state->q);
  free(state->qold);
  free(state->res);
  free(state->adt);
}
