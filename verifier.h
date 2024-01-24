#pragma once
#include <queue>

#include "graph.h"
#include "parlay/internal/get_time.h"

bool essentiallyEqual(float a, float b) {
  constexpr float eps = 1e-3;
  return fabs(a - b) <= ((fabs(a) > fabs(b) ? fabs(b) : fabs(a)) * eps);
}

bool check_equal(const sequence<EdgeTy> &d1, const sequence<EdgeTy> &d2) {
  if constexpr (is_integral_v<EdgeTy>) {
    return d1 == d2;
  } else {
    if (d1.size() != d2.size()) {
      return false;
    }
    for (size_t i = 0; i < d1.size(); i++) {
      if (!essentiallyEqual(d1[i], d2[i])) {
        return false;
      }
    }
    return true;
  }
}

namespace internal_SSSP {
#include "sssp.h"

template <class Algo>
sequence<EdgeTy> run_regular(
    Algo &algo, const sequence<pair<NodeId, NodeId>> &query_pairs) {
  // query graph
  unordered_map<NodeId, NodeId> sources_id;
  sequence<NodeId> sources;
  size_t num_sources = 0;
  for (size_t i = 0; i < query_pairs.size(); i++) {
    NodeId u = query_pairs[i].first;
    if (sources_id.find(u) == sources_id.end()) {
      sources_id[u] = num_sources++;
      sources.push_back(u);
    }
  }
  sequence<sequence<EdgeTy>> exp_dist(num_sources);
  for (size_t i = 0; i < num_sources; i++) {
    exp_dist[i] = algo.sssp(sources[i]);
  }
  sequence<EdgeTy> exp_ans(query_pairs.size(), DIST_MAX);
  parallel_for(0, query_pairs.size(), [&](size_t i) {
    NodeId u = query_pairs[i].first, v = query_pairs[i].second;
    NodeId u_id = sources_id[u];
    exp_ans[i] = exp_dist[u_id][v];
  });
  return exp_ans;
}

template <class Algo>
sequence<EdgeTy> run_vertex_cover(
    Algo &algo, const sequence<pair<NodeId, NodeId>> &query_pairs) {
  // query graph
  unordered_map<NodeId, NodeId> sources_id;
  sequence<NodeId> sources;
  sequence<sequence<NodeId>> queries;
  size_t num_sources = 0;
  for (size_t i = 0; i < query_pairs.size(); i++) {
    NodeId u = query_pairs[i].first, v = query_pairs[i].second;
    if (sources_id.find(u) == sources_id.end()) {
      sources_id[u] = num_sources++;
      sources.push_back(u);
      queries.push_back({});
    }
    if (sources_id.find(v) == sources_id.end()) {
      sources_id[v] = num_sources++;
      sources.push_back(v);
      queries.push_back({});
    }
    queries[sources_id[u]].push_back(sources_id[v]);
    queries[sources_id[v]].push_back(sources_id[u]);
  }

  // min vertex cover
  function<pair<size_t, size_t>()> min_vertex_cover = [&]() {
    size_t cover_size = num_sources;
    size_t cover = std::numeric_limits<size_t>::max();
    parallel_for(0, 1 << num_sources, [&](size_t bitmask) {
      if ((size_t)__builtin_popcountll(bitmask) >= cover_size) return;
      for (NodeId u = 0; u < num_sources; u++) {
        if (bitmask & (1 << u)) continue;
        for (NodeId v : queries[u]) {
          if (bitmask & (1 << v)) continue;
          return;
        }
      }
      if (write_min(&cover_size, (size_t)__builtin_popcountll(bitmask),
                    std::less<>())) {
        write_min(&cover, bitmask, [](size_t a, size_t b) {
          return __builtin_popcountll(a) < __builtin_popcountll(b);
        });
      }
    });
    assert(__builtin_popcountll(cover) == (int)cover_size);
    return make_pair(cover_size, cover);
  };

  function<pair<size_t, size_t>()> greedy_vertex_cover = [&]() {
    vector<int> degree(num_sources);
    priority_queue<pair<int, size_t>> pq;
    for (NodeId u = 0; u < num_sources; u++) {
      degree[u] = queries[u].size();
      pq.emplace(degree[u], u);
    }
    size_t cover_size = 0;
    size_t cover = 0;
    while (!pq.empty()) {
      auto [d, u] = pq.top();
      pq.pop();
      if (degree[u] != d) continue;
      if (cover & (1 << u)) continue;
      cover |= (1 << u);
      cover_size++;
      for (NodeId v : queries[u]) {
        if (cover & (1 << v)) continue;
        degree[v]--;
        if (degree[v] <= 0) continue;
        pq.emplace(degree[v], v);
      }
    }
    return make_pair(cover_size, cover);
  };

  size_t cover, cover_size;
  if (num_sources <= 20) {
    tie(cover_size, cover) = min_vertex_cover();
  } else {
    tie(cover_size, cover) = greedy_vertex_cover();
  }

  // sssp
  sequence<sequence<EdgeTy>> exp_dist(num_sources);
  for (size_t i = 0; i < num_sources; i++) {
    if (cover >> i & 1) {
      exp_dist[i] = algo.sssp(sources[i]);
    }
  }

  // unmap
  sequence<EdgeTy> exp_ans(query_pairs.size(), DIST_MAX);
  parallel_for(0, query_pairs.size(), [&](size_t i) {
    NodeId u = query_pairs[i].first, v = query_pairs[i].second;
    NodeId u_id = sources_id[u], v_id = sources_id[v];
    if (cover & (1 << u_id)) {
      exp_ans[i] = exp_dist[u_id][v];
    } else if (cover & (1 << v_id)) {
      exp_ans[i] = exp_dist[v_id][u];
    }
  });

  return exp_ans;
}
}  // namespace internal_SSSP

namespace internal_PPSP {
#include "ppsp.h"

template <class Algo>
sequence<EdgeTy> run(Algo &algo,
                     const sequence<pair<NodeId, NodeId>> &query_pairs) {
  sequence<EdgeTy> exp_ans(query_pairs.size(), DIST_MAX);
  for (size_t i = 0; i < query_pairs.size(); i++) {
    NodeId s = query_pairs[i].first, t = query_pairs[i].second;
    exp_ans[i] = algo.ppsp(s, t);
  }
  return exp_ans;
}
}  // namespace internal_PPSP
