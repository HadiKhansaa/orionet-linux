#pragma once
#include "graph.h"
#include "parlay/parallel.h"
#include "parlay/sequence.h"
#include "utils.h"

using namespace parlay;
using namespace std;

inline NodeId find_compress(NodeId i, sequence<NodeId> &parents) {
  NodeId j = i;
  if (parents[j] == j) return j;
  do {
    j = parents[j];
  } while (parents[j] != j);
  NodeId tmp;
  while ((tmp = parents[i]) > j) {
    parents[i] = j;
    i = tmp;
  }
  return j;
}

inline bool unite_impl(NodeId u_orig, NodeId v_orig,
                       sequence<NodeId> &parents) {
  NodeId u = u_orig;
  NodeId v = v_orig;
  while (u != v) {
    u = find_compress(u, parents);
    v = find_compress(v, parents);
    if (u > v && parents[u] == u &&
        atomic_compare_and_swap(&parents[u], u, v)) {
      return true;
    } else if (v > u && parents[v] == v &&
               atomic_compare_and_swap(&parents[v], v, u)) {
      return true;
    }
  }
  return false;
}

// Returns the ids of vertices in the largest connected components.
sequence<NodeId> get_largest_cc(const Graph &G) {
  size_t n = G.n;
  sequence<NodeId> parents(n);
  parallel_for(0, n, [&](size_t i) { parents[i] = i; });
  parallel_for(0, n, [&](NodeId u) {
    parallel_for(
        G.offset[u], G.offset[u + 1],
        [&](EdgeId i) {
          NodeId v = G.edge[i].v;
          unite_impl(u, v, parents);
        },
        BLOCK_SIZE);
  });
  parallel_for(0, n, [&](size_t i) { parents[i] = find_compress(i, parents); });
  auto histogram = histogram_by_key(parents);
  size_t largest_size = 0;
  parallel_for(0, histogram.size(), [&](size_t i) {
    write_max(&largest_size, static_cast<size_t>(histogram[i].second));
  });
  NodeId largest_id = 0;
  parallel_for(0, histogram.size(), [&](size_t i) {
    if (histogram[i].second == largest_size) {
      largest_id = histogram[i].first;
    }
  });
  auto pred =
      delayed_seq<bool>(n, [&](size_t i) { return parents[i] == largest_id; });
  auto largest_cc = pack_index<NodeId>(pred);
  printf("Size of the largest CC: %zu\n", largest_size);
  return largest_cc;
}
