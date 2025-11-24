#define _POSIX_C_SOURCE 199309L

#include "runtime.h"

#include <stdlib.h>
#include <time.h>

typedef struct {
  double latency_us;
  double bandwidth_GBps;
  double total_delay_sec;
  size_t total_bytes;
  size_t message_count;
  int initialized;
} NetworkState;

static NetworkState g_net = {
    .latency_us = -1.0,
    .bandwidth_GBps = -1.0,
    .total_delay_sec = 0.0,
    .total_bytes = 0,
    .message_count = 0,
    .initialized = 0};

static double parse_env_double(const char *env_name, double fallback) {
  const char *val = getenv(env_name);
  if (!val) return fallback;
  return atof(val);
}

static void ensure_network_defaults(void) {
  if (g_net.initialized) return;
  g_net.latency_us = parse_env_double("NETWORK_LATENCY_US", 1.0);
  g_net.bandwidth_GBps = parse_env_double("NETWORK_BANDWIDTH_GBPS", 12.5);
  if (g_net.latency_us < 0.0) g_net.latency_us = 0.0;
  if (g_net.bandwidth_GBps <= 0.0) g_net.bandwidth_GBps = 1.0;
  g_net.total_delay_sec = 0.0;
  g_net.total_bytes = 0;
  g_net.message_count = 0;
  g_net.initialized = 1;
}

void runtime_network_set_params(double latency_us, double bandwidth_GBps) {
  ensure_network_defaults();
  if (latency_us < 0.0) latency_us = g_net.latency_us;
  if (bandwidth_GBps <= 0.0) bandwidth_GBps = g_net.bandwidth_GBps;
  g_net.latency_us = latency_us;
  g_net.bandwidth_GBps = bandwidth_GBps;
}

double runtime_network_latency_us(void) {
  ensure_network_defaults();
  return g_net.latency_us;
}

double runtime_network_bandwidth_GBps(void) {
  ensure_network_defaults();
  return g_net.bandwidth_GBps;
}

void runtime_network_reset_stats(void) {
  ensure_network_defaults();
  g_net.total_delay_sec = 0.0;
  g_net.total_bytes = 0;
  g_net.message_count = 0;
}

void runtime_network_apply_delay(size_t bytes) {
  ensure_network_defaults();
  double seconds = g_net.latency_us * 1e-6;
  if (bytes > 0 && g_net.bandwidth_GBps > 0.0) {
    seconds += ((double)bytes) / (g_net.bandwidth_GBps * 1e9);
  }
  g_net.total_bytes += bytes;
  g_net.message_count += 1;
  g_net.total_delay_sec += seconds;
  if (seconds <= 0.0) return;
  struct timespec ts;
  ts.tv_sec = (time_t)seconds;
  ts.tv_nsec = (long)((seconds - (double)ts.tv_sec) * 1e9);
  if (ts.tv_nsec < 0) ts.tv_nsec = 0;
  nanosleep(&ts, NULL);
}

double runtime_network_total_delay(void) {
  ensure_network_defaults();
  return g_net.total_delay_sec;
}

size_t runtime_network_total_bytes(void) {
  ensure_network_defaults();
  return g_net.total_bytes;
}

size_t runtime_network_message_count(void) {
  ensure_network_defaults();
  return g_net.message_count;
}
