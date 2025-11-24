  #include "runtime.h"

#include <stdbool.h>
#include <stddef.h>
#include <string.h>

typedef enum {
  LOOP_ACCESS_DIRECT = 0,
  LOOP_ACCESS_INDIRECT = 1
} LoopAccessType;

typedef enum {
  LOOP_MODE_READ = 0,
  LOOP_MODE_WRITE = 1,
  LOOP_MODE_RW = 2,
  LOOP_MODE_INC = 3
} LoopAccessMode;

typedef struct {
  const char *dataset;
  LoopAccessType type;
  LoopAccessMode mode;
} LoopAccess;

typedef struct {
  const char *name;
  const LoopAccess *accesses;
  int num_accesses;
} LoopDescriptor;

typedef struct {
  const char *dataset;
  int pending_layers;
  int required_depth;
} DatasetState;

static bool mode_has_read(LoopAccessMode mode) {
  return mode == LOOP_MODE_READ || mode == LOOP_MODE_RW;
}

static bool mode_has_write(LoopAccessMode mode) {
  return mode == LOOP_MODE_WRITE || mode == LOOP_MODE_RW ||
         mode == LOOP_MODE_INC;
}

static DatasetState *get_dataset_state(DatasetState *states, int *count,
                                       const char *dataset) {
  for (int i = 0; i < *count; ++i) {
    if (strcmp(states[i].dataset, dataset) == 0) {
      return &states[i];
    }
  }
  DatasetState *state = &states[*count];
  state->dataset = dataset;
  state->pending_layers = 0;
  state->required_depth = 0;
  (*count)++;
  return state;
}

static int compute_halo_depth(const LoopDescriptor *loops, int loop_count) {
  DatasetState states[16];
  int state_count = 0;

  for (int l = 0; l < loop_count; ++l) {
    const LoopDescriptor *loop = &loops[l];
    for (int a = 0; a < loop->num_accesses; ++a) {
      const LoopAccess *access = &loop->accesses[a];
      DatasetState *state =
          get_dataset_state(states, &state_count, access->dataset);

      if (access->type == LOOP_ACCESS_DIRECT) {
        if (mode_has_write(access->mode)) {
          state->pending_layers = 0;
        }
        continue;
      }

      const int base_depth = 1;
      if (state->required_depth < base_depth) {
        state->required_depth = base_depth;
      }

      if (mode_has_write(access->mode)) {
        state->pending_layers += 1;
        int needed_for_write = base_depth + state->pending_layers - 1;
        if (needed_for_write > state->required_depth) {
          state->required_depth = needed_for_write;
        }
      }

      if (mode_has_read(access->mode)) {
        int needed_for_read = base_depth + state->pending_layers;
        if (needed_for_read > state->required_depth) {
          state->required_depth = needed_for_read;
        }
      }
    }
  }

  int max_depth = 0;
  for (int i = 0; i < state_count; ++i) {
    if (states[i].required_depth > max_depth) {
      max_depth = states[i].required_depth;
    }
  }

  if (max_depth == 0) {
    max_depth = 1; /* default to single-layer halos */
  }
  return max_depth;
}

int airfoil_loop_chain_halo_depth(void) {
  static const LoopAccess adt_calc_accesses[] = {
      {"q", LOOP_ACCESS_INDIRECT, LOOP_MODE_READ},
      {"adt", LOOP_ACCESS_DIRECT, LOOP_MODE_WRITE},
  };

  static const LoopAccess res_calc_accesses[] = {
      {"q", LOOP_ACCESS_INDIRECT, LOOP_MODE_READ},
      {"adt", LOOP_ACCESS_INDIRECT, LOOP_MODE_READ},
      {"res", LOOP_ACCESS_INDIRECT, LOOP_MODE_INC},
  };

  static const LoopAccess bres_calc_accesses[] = {
      {"q", LOOP_ACCESS_INDIRECT, LOOP_MODE_READ},
      {"adt", LOOP_ACCESS_INDIRECT, LOOP_MODE_READ},
      {"res", LOOP_ACCESS_INDIRECT, LOOP_MODE_INC},
  };

  static const LoopAccess update_accesses[] = {
      {"res", LOOP_ACCESS_DIRECT, LOOP_MODE_READ},
      {"adt", LOOP_ACCESS_DIRECT, LOOP_MODE_READ},
      {"q", LOOP_ACCESS_DIRECT, LOOP_MODE_RW},
  };

  static const LoopDescriptor airfoil_loops[] = {
      {"adt_calc", adt_calc_accesses,
       (int)(sizeof(adt_calc_accesses) / sizeof(adt_calc_accesses[0]))},
      {"res_calc", res_calc_accesses,
       (int)(sizeof(res_calc_accesses) / sizeof(res_calc_accesses[0]))},
      {"bres_calc", bres_calc_accesses,
       (int)(sizeof(bres_calc_accesses) / sizeof(bres_calc_accesses[0]))},
      {"update", update_accesses,
       (int)(sizeof(update_accesses) / sizeof(update_accesses[0]))},
  };

  return compute_halo_depth(airfoil_loops,
                            (int)(sizeof(airfoil_loops) /
                                   sizeof(airfoil_loops[0])));
}
