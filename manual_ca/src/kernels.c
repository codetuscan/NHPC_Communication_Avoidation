#include "runtime.h"

#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double gam = 1.4;
static const double gm1 = 0.4;
static const double cfl = 0.9;
static const double eps = 0.05;
static const double u_inf = 0.47328638264796903;
static const double e_inf = 2.612000000000001;
static const double qinf_arr[NUM_VARS] = {1.0, 1.0 * u_inf, 0.0, 1.0 * e_inf};

void kernel_save_soln(const Partition *part, double *q, double *qold) {
  for (int cell = 0; cell < part->n_owned * NUM_VARS; ++cell) {
    qold[cell] = q[cell];
  }
}

void kernel_adt_calc(const Mesh *mesh, const Partition *part,
                     int start, int end, double *q, double *adt) {
  if (end > part->n_local_total) end = part->n_local_total;
  for (int i = start; i < end; ++i) {
    int cell_gid = part->local2global[i];
    int n0 = mesh->cell[4 * cell_gid + 0];
    int n1 = mesh->cell[4 * cell_gid + 1];
    int n2 = mesh->cell[4 * cell_gid + 2];
    int n3 = mesh->cell[4 * cell_gid + 3];

    const double *x = mesh->x;
    const double *x1 = &x[2 * n0];
    const double *x2 = &x[2 * n1];
    const double *x3 = &x[2 * n2];
    const double *x4 = &x[2 * n3];

  double *qc = &q[NUM_VARS * i];

    double ri = 1.0f / qc[0];
    double u = ri * qc[1];
    double v = ri * qc[2];
    double c = sqrt(gam * gm1 * (ri * qc[3] - 0.5f * (u * u + v * v)));

    double dx, dy;
    double adti = 0.0;

    dx = x2[0] - x1[0];
    dy = x2[1] - x1[1];
    adti += fabs(u * dy - v * dx) + c * sqrt(dx * dx + dy * dy);

    dx = x3[0] - x2[0];
    dy = x3[1] - x2[1];
    adti += fabs(u * dy - v * dx) + c * sqrt(dx * dx + dy * dy);

    dx = x4[0] - x3[0];
    dy = x4[1] - x3[1];
    adti += fabs(u * dy - v * dx) + c * sqrt(dx * dx + dy * dy);

    dx = x1[0] - x4[0];
    dy = x1[1] - x4[1];
    adti += fabs(u * dy - v * dx) + c * sqrt(dx * dx + dy * dy);

    adt[i] = adti / cfl;
  }
}

void kernel_res_calc(const Mesh *mesh, const Partition *part,
                     double *q, double *adt, double *res) {
  for (int idx = 0; idx < part->local_edge_count; ++idx) {
    int edge_gid = part->local_edges[idx];
    int node0 = mesh->edge[2 * edge_gid + 0];
    int node1 = mesh->edge[2 * edge_gid + 1];
    int cell0 = mesh->ecell[2 * edge_gid + 0];
    int cell1 = mesh->ecell[2 * edge_gid + 1];
    if (cell0 < 0 || cell1 < 0) continue;
    int l0 = part->global2local[cell0];
    int l1 = part->global2local[cell1];
    if (l0 < 0 || l1 < 0) continue;

    double dx = mesh->x[2 * node0 + 0] - mesh->x[2 * node1 + 0];
    double dy = mesh->x[2 * node0 + 1] - mesh->x[2 * node1 + 1];

    double *q0 = &q[NUM_VARS * l0];
    double *q1 = &q[NUM_VARS * l1];
    double *r0 = &res[NUM_VARS * l0];
    double *r1 = &res[NUM_VARS * l1];

    double ri = 1.0f / q0[0];
    double p0 = gm1 * (q0[3] - 0.5f * ri * (q0[1] * q0[1] + q0[2] * q0[2]));
    double vol0 = ri * (q0[1] * dy - q0[2] * dx);

    ri = 1.0f / q1[0];
    double p1 = gm1 * (q1[3] - 0.5f * ri * (q1[1] * q1[1] + q1[2] * q1[2]));
    double vol1 = ri * (q1[1] * dy - q1[2] * dx);

    double mu = 0.5f * (adt[l0] + adt[l1]) * eps;

    double flux;

    flux = 0.5f * (vol0 * q0[0] + vol1 * q1[0]) + mu * (q0[0] - q1[0]);
    r0[0] += flux;
    r1[0] -= flux;

    flux = 0.5f * (vol0 * q0[1] + p0 * dy + vol1 * q1[1] + p1 * dy) +
           mu * (q0[1] - q1[1]);
    r0[1] += flux;
    r1[1] -= flux;

    flux = 0.5f * (vol0 * q0[2] - p0 * dx + vol1 * q1[2] - p1 * dx) +
           mu * (q0[2] - q1[2]);
    r0[2] += flux;
    r1[2] -= flux;

    flux = 0.5f * (vol0 * (q0[3] + p0) + vol1 * (q1[3] + p1)) +
           mu * (q0[3] - q1[3]);
    r0[3] += flux;
    r1[3] -= flux;
  }
}

void kernel_bres_calc(const Mesh *mesh, const Partition *part,
                      double *q, double *adt, double *res) {
  (void)adt; /* single cell adt already accounted via res_calc */
  for (int idx = 0; idx < part->local_bedge_count; ++idx) {
    int b = part->local_bedges[idx];
    int node0 = mesh->bedge[2 * b + 0];
    int node1 = mesh->bedge[2 * b + 1];
    int cell = mesh->becell[b];
    int l = part->global2local[cell];
    if (l < 0) continue;

    double dx = mesh->x[2 * node0 + 0] - mesh->x[2 * node1 + 0];
    double dy = mesh->x[2 * node0 + 1] - mesh->x[2 * node1 + 1];

    double *qc = &q[NUM_VARS * l];
    double *rc = &res[NUM_VARS * l];

    double ri = 1.0f / qc[0];
    double p = gm1 * (qc[3] - 0.5f * ri * (qc[1] * qc[1] + qc[2] * qc[2]));

    if (mesh->bound[b] == 1) {
      rc[1] += +p * dy;
      rc[2] += -p * dx;
    } else {
      double vol = ri * (qc[1] * dy - qc[2] * dx);
      double ri_inf = 1.0f / qinf_arr[0];
      double p_inf = gm1 * (qinf_arr[3] - 0.5f * ri_inf *
                                       (qinf_arr[1] * qinf_arr[1] +
                                        qinf_arr[2] * qinf_arr[2]));
      double vol_inf = ri_inf * (qinf_arr[1] * dy - qinf_arr[2] * dx);
      double mu = adt[l] * eps;

      double flux;
      flux = 0.5f * (vol * qc[0] + vol_inf * qinf_arr[0]) +
             mu * (qc[0] - qinf_arr[0]);
      rc[0] += flux;
      flux = 0.5f * (vol * qc[1] + p * dy + vol_inf * qinf_arr[1] + p_inf * dy) +
             mu * (qc[1] - qinf_arr[1]);
      rc[1] += flux;
      flux = 0.5f * (vol * qc[2] - p * dx + vol_inf * qinf_arr[2] - p_inf * dx) +
             mu * (qc[2] - qinf_arr[2]);
      rc[2] += flux;
      flux = 0.5f * (vol * (qc[3] + p) + vol_inf * (qinf_arr[3] + p_inf)) +
             mu * (qc[3] - qinf_arr[3]);
      rc[3] += flux;
    }
  }
}

double kernel_update(const Partition *part, double *qold,
                     double *q, double *res, double *adt) {
  double rms = 0.0;
  for (int i = 0; i < part->n_owned; ++i) {
    double adti = 1.0f / adt[i];
    double *q_o = &qold[NUM_VARS * i];
    double *q_n = &q[NUM_VARS * i];
    double *r = &res[NUM_VARS * i];
    for (int n = 0; n < NUM_VARS; ++n) {
      double del = adti * r[n];
      q_n[n] = q_o[n] - del;
      r[n] = 0.0;
      rms += del * del;
    }
  }
  return rms;
}

void kernel_reset_residual(const Partition *part, double *res) {
  for (int i = 0; i < part->n_local_total * NUM_VARS; ++i) {
    res[i] = 0.0;
  }
}

void kernel_clear_halo_res(const Partition *part, double *res) {
  for (int i = part->n_owned; i < part->n_local_total; ++i) {
    double *r = &res[NUM_VARS * i];
    for (int n = 0; n < NUM_VARS; ++n) r[n] = 0.0;
  }
}
