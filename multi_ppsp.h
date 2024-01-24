#pragma once
#include "graph.h"
#include "hashbag.h"
#include "parlay/internal/get_time.h"
using namespace std;
using namespace parlay;

constexpr size_t LOCAL_QUEUE_SIZE = 4096;
constexpr size_t DEG_THLD = 20;
constexpr size_t PPSP_SAMPLES = 1000;

enum Algorithm { rho_stepping = 0, delta_stepping, bellman_ford };

class PPSP {
 protected:
  const Graph &G;
  const size_t max_sources;
  bool sparse;
  const int sd_scale;
  size_t frontier_size;
  hashbag<NodeId> bag;
  sequence<EdgeTy> dist;
  sequence<NodeId> frontier;
  sequence<atomic<bool>> in_frontier;
  sequence<atomic<bool>> in_next_frontier;

  size_t n;
  size_t num_sources;
  NodeId processing_set;
  unordered_map<NodeId, NodeId> sources_id;
  sequence<NodeId> sources;
  sequence<sequence<pair<NodeId, NodeId>>> queries;
  sequence<EdgeTy> vertex_threshold;
  sequence<EdgeTy> edge_threshold;

  inline NodeId sNode(NodeId u, NodeId sid) { return u * num_sources + sid; }
  inline NodeId get_source(NodeId u) { return u % num_sources; }
  inline NodeId get_vertex(NodeId u) { return u / num_sources; }

  void update_processing_set() {
    if (sparse) {
      auto state = delayed_seq<NodeId>(frontier_size, [&](size_t i) {
        return static_cast<NodeId>(1 << get_source(frontier[i]));
      });
      processing_set = reduce(state, parlay::bit_or<NodeId>());
    } else {
      auto state = delayed_seq<NodeId>(n, [&](size_t i) {
        if (!in_frontier[i]) {
          return static_cast<NodeId>(0);
        }
        return static_cast<NodeId>(1 << get_source(i));
      });
      processing_set = reduce(state, parlay::bit_or<NodeId>());
    }
  }

  void update_vertex_threshold(NodeId s) {
    EdgeTy threshold = 0;
    for (auto [vid, eid] : queries[s]) {
      if (edge_threshold[eid] != DIST_MAX) {
        threshold = max(threshold, edge_threshold[eid]);
      } else if (processing_set >> vid & 1) {
        return;
      }
    }
    write_min(&vertex_threshold[s], threshold);
  }

  void update_edge_threshold(NodeId s_u) {
    NodeId s = get_source(s_u);
    NodeId u = get_vertex(s_u);
    for (size_t i = 0; i < queries[s].size(); i++) {
      NodeId t = queries[s][i].first;
      if (dist[sNode(u, t)] != DIST_MAX) {
        NodeId edge_id = queries[s][i].second;
        if (write_min(&edge_threshold[edge_id],
                      dist[s_u] + dist[sNode(u, t)])) {
          update_vertex_threshold(s);
          update_vertex_threshold(t);
        }
      }
    }
  }

  bool prune(NodeId s_u) {
    if (dist[s_u] * 2 >= vertex_threshold[get_source(s_u)]) {
      return true;
    }
    return false;
  }

  void add_to_frontier(NodeId v) {
    if (prune(v)) return;
    if (sparse) {
      if (!in_frontier[v] &&
          compare_and_swap(&in_next_frontier[v], false, true)) {
        bag.insert(v);
      }
    } else {  // dense
      if (!in_frontier[v] && !in_next_frontier[v]) {
        in_next_frontier[v] = true;
      }
    }
  }

  size_t estimate_size() {
    static uint32_t seed = 10086;
    size_t hits = 0;
    for (size_t i = 0; i < PPSP_SAMPLES; i++) {
      NodeId u = hash32(seed) % n;
      if (in_frontier[u]) {
        hits++;
      }
      seed++;
    }
    return hits * n / PPSP_SAMPLES;
  }

  size_t sparse_relax() {
    bool super_sparse = true;

    EdgeTy th = get_threshold();

    parallel_for(0, frontier_size, [&](size_t i) {
      NodeId s_f = frontier[i];
      in_frontier[s_f] = false;
      if (dist[s_f] > th) {
        add_to_frontier(s_f);
      } else {
        size_t _n = G.offset[get_vertex(s_f) + 1] - G.offset[get_vertex(s_f)];
        if (super_sparse && _n < LOCAL_QUEUE_SIZE) {
          NodeId local_queue[LOCAL_QUEUE_SIZE];
          size_t front = 0, rear = 0;
          local_queue[rear++] = s_f;
          while (front < rear && rear < LOCAL_QUEUE_SIZE) {
            NodeId s_u = local_queue[front++];
            size_t deg =
                G.offset[get_vertex(s_u) + 1] - G.offset[get_vertex(s_u)];
            if (deg >= LOCAL_QUEUE_SIZE || dist[s_u] > th) {
              add_to_frontier(s_u);
              continue;
            }
            if (G.symmetrized) {
              EdgeTy temp_dist = dist[s_u];
              for (EdgeId es = G.offset[get_vertex(s_u)];
                   es < G.offset[get_vertex(s_u) + 1]; es++) {
                NodeId v = G.edge[es].v;
                NodeId s_v = sNode(v, get_source(s_u));
                EdgeTy w = G.edge[es].w;
                if (dist[s_v] != DIST_MAX) {
                  temp_dist = min(temp_dist, dist[s_v] + w);
                }
              }
              if (write_min(&dist[s_u], temp_dist)) {
                update_edge_threshold(s_u);
              }
            }
            for (EdgeId es = G.offset[get_vertex(s_u)];
                 es < G.offset[get_vertex(s_u) + 1]; es++) {
              NodeId v = G.edge[es].v;
              NodeId s_v = sNode(v, get_source(s_u));
              EdgeTy w = G.edge[es].w;
              if (write_min(&dist[s_v], dist[s_u] + w)) {
                update_edge_threshold(s_v);
                if (rear < LOCAL_QUEUE_SIZE) {
                  if (prune(s_v)) {
                    continue;
                  }
                  local_queue[rear++] = s_v;
                } else {
                  add_to_frontier(s_v);
                }
              }
            }
          }
          for (size_t j = front; j < rear; j++) {
            add_to_frontier(local_queue[j]);
          }
        } else {
          blocked_for(G.offset[get_vertex(s_f)], G.offset[get_vertex(s_f) + 1],
                      BLOCK_SIZE, [&](size_t, size_t _s, size_t _e) {
                        if (G.symmetrized) {
                          EdgeTy temp_dist = dist[s_f];
                          for (EdgeId es = _s; es < _e; es++) {
                            NodeId v = G.edge[es].v;
                            NodeId s_v = sNode(v, get_source(s_f));
                            EdgeTy w = G.edge[es].w;
                            if (dist[s_v] != DIST_MAX) {
                              temp_dist = min(temp_dist, dist[s_v] + w);
                            }
                          }
                          if (write_min(&dist[s_f], temp_dist)) {
                            update_edge_threshold(s_f);
                            add_to_frontier(s_f);
                          }
                        }
                        for (EdgeId es = _s; es < _e; es++) {
                          NodeId v = G.edge[es].v;
                          NodeId s_v = sNode(v, get_source(s_f));
                          EdgeTy w = G.edge[es].w;
                          if (write_min(&dist[s_v], dist[s_f] + w)) {
                            update_edge_threshold(s_v);
                            add_to_frontier(s_v);
                          }
                        }
                      });
        }
      }
    });
    swap(in_frontier, in_next_frontier);
    return bag.pack_into(make_slice(frontier));
  }

  size_t dense_relax() {
    while (estimate_size() >= n / sd_scale) {
      EdgeTy th = get_threshold();
      parallel_for(0, n, [&](NodeId s_u) {
        if (in_frontier[s_u]) {
          in_frontier[s_u] = false;
          if (dist[s_u] > th) {
            in_next_frontier[s_u] = true;
          } else {
            blocked_for(G.offset[get_vertex(s_u)],
                        G.offset[get_vertex(s_u) + 1], BLOCK_SIZE,
                        [&](size_t, size_t _s, size_t _e) {
                          if (G.symmetrized) {
                            EdgeTy temp_dist = dist[s_u];
                            for (size_t es = _s; es < _e; es++) {
                              NodeId v = G.edge[es].v;
                              NodeId s_v = sNode(v, get_source(s_u));
                              EdgeTy w = G.edge[es].w;
                              if (dist[s_v] != DIST_MAX) {
                                temp_dist = min(temp_dist, dist[s_v] + w);
                              }
                            }
                            if (write_min(&dist[s_u], temp_dist)) {
                              update_edge_threshold(s_u);
                              add_to_frontier(s_u);
                            }
                          }
                          for (size_t es = _s; es < _e; es++) {
                            NodeId v = G.edge[es].v;
                            NodeId s_v = sNode(v, get_source(s_u));
                            EdgeTy w = G.edge[es].w;
                            if (write_min(&dist[s_v], dist[s_u] + w)) {
                              update_edge_threshold(s_v);
                              add_to_frontier(s_v);
                            }
                          }
                        });
          }
        }
      });
      swap(in_frontier, in_next_frontier);
    }
    return count(in_frontier, true);
  }

  void sparse2dense() {
    // parallel_for(0, frontier_size, [&](size_t i) {
    // NodeId u = frontier[i];
    // assert(in_frontier[u] == true);
    //  in_frontier[u] = true;
    //});
  }

  void dense2sparse() {
    auto identity = delayed_seq<NodeId>(n, [&](NodeId i) { return i; });
    pack_into_uninitialized(identity, in_frontier, frontier);
  }

  void map_queries(const sequence<pair<NodeId, NodeId>> query_pairs) {
    num_sources = 0;
    sources_id.clear();
    sources.clear();
    queries.clear();
    vertex_threshold.clear();
    edge_threshold = sequence<EdgeTy>(query_pairs.size(), DIST_MAX);
    for (size_t i = 0; i < query_pairs.size(); i++) {
      NodeId u = query_pairs[i].first, v = query_pairs[i].second;
      if (sources_id.find(u) == sources_id.end()) {
        sources_id[u] = num_sources++;
        sources.push_back(u);
        queries.push_back({});
        vertex_threshold.push_back(DIST_MAX);
      }
      if (sources_id.find(v) == sources_id.end()) {
        sources_id[v] = num_sources++;
        sources.push_back(v);
        queries.push_back({});
        vertex_threshold.push_back(DIST_MAX);
      }
      queries[sources_id[u]].push_back(make_pair(sources_id[v], i));
      queries[sources_id[v]].push_back(make_pair(sources_id[u], i));
    }
    assert(num_sources <= max_sources);
  }

  virtual void init() = 0;
  virtual EdgeTy get_threshold() = 0;

 public:
  PPSP() = delete;
  PPSP(const Graph &_G, size_t _max_sources)
      : G(_G),
        max_sources(_max_sources),
        sd_scale(G.m / G.n),
        bag(G.n * max_sources) {
    printf("max_sources: %zu\n", max_sources);
    assert(max_sources <= (1ULL << (sizeof(NodeId) * 8)) / G.n);
    dist = sequence<EdgeTy>::uninitialized(G.n * max_sources);
    frontier = sequence<NodeId>::uninitialized(G.n * max_sources);
    in_frontier = sequence<atomic<bool>>::uninitialized(G.n * max_sources);
    in_next_frontier = sequence<atomic<bool>>::uninitialized(G.n * max_sources);
  }
  sequence<EdgeTy> ppsp(const sequence<pair<NodeId, NodeId>> &query_pairs) {
    if (!G.weighted) {
      fprintf(stderr, "Error: Input graph is unweighted\n");
      exit(EXIT_FAILURE);
    }

    map_queries(query_pairs);
    n = G.n * num_sources;

    init();
    parallel_for(0, n, [&](NodeId i) {
      dist[i] = DIST_MAX;
      in_frontier[i] = in_next_frontier[i] = false;
    });

    frontier_size = 0;
    for (size_t i = 0; i < sources.size(); i++) {
      NodeId u = sources[i];
      NodeId s_u = sNode(u, i);
      dist[s_u] = 0;
      in_frontier[s_u] = true;
      frontier[frontier_size++] = s_u;
    }
    sparse = true;

    while (frontier_size) {
      update_processing_set();
      for (size_t i = 0; i < num_sources; i++) {
        update_vertex_threshold(i);
      }
      if (sparse) {
        frontier_size = sparse_relax();
      } else {
        frontier_size = dense_relax();
      }
      bool next_sparse = (frontier_size < n / sd_scale) ? true : false;
      if (sparse && !next_sparse) {
        sparse2dense();
      } else if (!sparse && next_sparse) {
        dense2sparse();
      }
      sparse = next_sparse;
    }

    sequence<EdgeTy> ans;
    for (auto [s, t] : query_pairs) {
      for (auto [vid, eid] : queries[sources_id[s]]) {
        if (vid == sources_id[t]) {
          ans.push_back(edge_threshold[eid]);
          break;
        }
      }
    }
    return ans;
  }
};

class Rho_Stepping : public PPSP {
  size_t rho;
  uint32_t seed;

 public:
  Rho_Stepping(const Graph &_G, size_t _max_sources, size_t _rho = 1 << 20)
      : PPSP(_G, _max_sources), rho(_rho) {
    seed = 0;
  }
  void init() override {}
  EdgeTy get_threshold() override {
    if (frontier_size <= rho) {
      if (sparse) {
        auto _dist = delayed_seq<EdgeTy>(
            frontier_size, [&](size_t i) { return dist[frontier[i]]; });
        return *max_element(_dist);
      } else {
        return DIST_MAX;
      }
    }
    EdgeTy sample_dist[PPSP_SAMPLES + 1];
    for (size_t i = 0; i <= PPSP_SAMPLES; i++) {
      if (sparse) {
        NodeId v = frontier[hash32(seed + i) % frontier_size];
        sample_dist[i] = dist[v];
      } else {
        NodeId v = hash32(seed + i) % n;
        if (in_frontier[v]) {
          sample_dist[i] = dist[v];
        } else {
          sample_dist[i] = DIST_MAX;
        }
      }
    }
    seed += PPSP_SAMPLES + 1;
    size_t id = 1.0 * rho / frontier_size * PPSP_SAMPLES;
    sort(sample_dist, sample_dist + PPSP_SAMPLES + 1);
    return sample_dist[id];
  }
};

class Delta_Stepping : public PPSP {
  EdgeTy delta;
  EdgeTy thres;

 public:
  Delta_Stepping(const Graph &_G, size_t _max_sources, EdgeTy _delta = 1 << 15)
      : PPSP(_G, _max_sources), delta(_delta) {}
  void init() override { thres = 0; }
  EdgeTy get_threshold() override {
    thres += delta;
    return thres;
  }
};

class Bellman_Ford : public PPSP {
 public:
  Bellman_Ford(const Graph &_G, size_t _max_sources) : PPSP(_G, _max_sources) {}
  void init() override {}
  EdgeTy get_threshold() override { return DIST_MAX; }
};
