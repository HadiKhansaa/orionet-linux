#pragma once
#include <queue>

#include "graph.h"
#include "parlay/internal/get_time.h"

bool essentiallyEqual(float a, float b) {
  constexpr float eps = 1e-3;
  return fabs(a - b) <= ((fabs(a) > fabs(b) ? fabs(b) : fabs(a)) * eps);
}

bool check_equal(const EdgeTy &d1, const EdgeTy &d2) {
  if constexpr (is_integral_v<EdgeTy>) {
    return d1 == d2;
  } else {
    return essentiallyEqual(d1, d2);
  }
}

namespace iternal {
#include "sssp.h"
}

template <typename EType>
void verifier(size_t s, size_t t, const Graph &G, EType dist) {
  internal::timer tm;

  size_t rho = 1 << 20;
  iternal::Rho_Stepping sssp(G, rho);
  auto exp_dist = sssp.sssp(s);

  // auto exp_dist = dijkstra(s, G);
  tm.stop();
  printf("SSSP running time: %-10f\n", tm.total_time());
  if constexpr (is_integral_v<EType>) {
    if (exp_dist[t] != dist) {
      string out =
          "exp_dist[" + to_string(t) + "]: " + to_string(exp_dist[t]) + " vs. ";
      out += "act_dist[" + to_string(t) + "]: " + to_string(dist) + "\n";
      cout << out;
    }
    assert(exp_dist[t] == dist);
  } else {
    if (!check_equal(exp_dist[t], dist)) {
      string out =
          "exp_dist[" + to_string(t) + "]: " + to_string(exp_dist[t]) + " vs. ";
      out += "act_dist[" + to_string(t) + "]: " + to_string(dist) + "\n";
      cout << out;
    }
    assert(check_equal(exp_dist[t], dist));
  }
}