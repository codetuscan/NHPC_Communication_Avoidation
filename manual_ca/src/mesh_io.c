#include "runtime.h"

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

int mesh_load(const char *path, Mesh *mesh) {
  FILE *fp = fopen(path, "r");
  if (!fp) {
    fprintf(stderr, "Failed to open mesh file %s\n", path);
    return 1;
  }

  if (fscanf(fp, "%d %d %d %d", &mesh->nnode, &mesh->ncell,
             &mesh->nedge, &mesh->nbedge) != 4) {
    fprintf(stderr, "Failed to read mesh sizes from %s\n", path);
    fclose(fp);
    return 1;
  }

  mesh->x = (double *)checked_malloc(sizeof(double) * mesh->nnode * 2);
  mesh->cell = (int *)checked_malloc(sizeof(int) * mesh->ncell * 4);
  mesh->edge = (int *)checked_malloc(sizeof(int) * mesh->nedge * 2);
  mesh->ecell = (int *)checked_malloc(sizeof(int) * mesh->nedge * 2);
  mesh->bedge = (int *)checked_malloc(sizeof(int) * mesh->nbedge * 2);
  mesh->becell = (int *)checked_malloc(sizeof(int) * mesh->nbedge);
  mesh->bound = (int *)checked_malloc(sizeof(int) * mesh->nbedge);

  for (int n = 0; n < mesh->nnode; ++n) {
    if (fscanf(fp, "%lf %lf", &mesh->x[2 * n], &mesh->x[2 * n + 1]) != 2) {
      fprintf(stderr, "Failed to read node coordinates\n");
      fclose(fp);
      return 1;
    }
  }
  for (int n = 0; n < mesh->ncell; ++n) {
    if (fscanf(fp, "%d %d %d %d",
               &mesh->cell[4 * n], &mesh->cell[4 * n + 1],
               &mesh->cell[4 * n + 2], &mesh->cell[4 * n + 3]) != 4) {
      fprintf(stderr, "Failed to read cell connectivity\n");
      fclose(fp);
      return 1;
    }
  }
  for (int n = 0; n < mesh->nedge; ++n) {
    if (fscanf(fp, "%d %d %d %d",
               &mesh->edge[2 * n], &mesh->edge[2 * n + 1],
               &mesh->ecell[2 * n], &mesh->ecell[2 * n + 1]) != 4) {
      fprintf(stderr, "Failed to read edge connectivity\n");
      fclose(fp);
      return 1;
    }
  }
  for (int n = 0; n < mesh->nbedge; ++n) {
    if (fscanf(fp, "%d %d %d %d",
               &mesh->bedge[2 * n], &mesh->bedge[2 * n + 1],
               &mesh->becell[n], &mesh->bound[n]) != 4) {
      fprintf(stderr, "Failed to read boundary edges\n");
      fclose(fp);
      return 1;
    }
  }

  fclose(fp);
  return 0;
}

void mesh_free(Mesh *mesh) {
  if (!mesh) return;
  free(mesh->x);
  free(mesh->cell);
  free(mesh->edge);
  free(mesh->ecell);
  free(mesh->bedge);
  free(mesh->becell);
  free(mesh->bound);
  memset(mesh, 0, sizeof(*mesh));
}
