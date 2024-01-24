#include "multi_ppsp.h"

#include <fstream>
#include <functional>
#include <numeric>
#include <sstream>

#include "connectivity.h"
#include "verifier.h"

using namespace std;
using namespace parlay;

constexpr int NUM_SRC = 5;
constexpr int NUM_ROUND = 5;

double geomean(const vector<double> &vec) {
  long double mean = 1;
  for(auto v: vec) {
    mean *= v;
  }
  return pow(mean, 1.0 / vec.size());
}

template <class Algo>
void run(Algo &algo, const Graph &G, bool verify, const Graph &Q,
         const sequence<NodeId> &largest_cc) {
  size_t m = largest_cc.size();
  vector<vector<double>> times(4);
  for (int round = 0; round < NUM_SRC; round++) {
    printf("Query %d:\n", round);
    sequence<pair<NodeId, NodeId>> queries;
    for (NodeId u = 0; u < Q.n; ++u) {
      for (size_t es = Q.offset[u]; es < Q.offset[u + 1]; ++es) {
        NodeId v = Q.edge[es].v;
        NodeId s = largest_cc[hash32(u + Q.n * round) % m];
        NodeId t = largest_cc[hash32(v + Q.n * round) % m];
        printf("source %zu: %-10u\tdestination %zu: %-10u\n", queries.size(), s,
               queries.size(), t);
        queries.push_back(make_pair(s, t));
      }
    }

    sequence<EdgeTy> ans;
    {
      double total_time = 0;
      for (int i = 0; i <= NUM_ROUND; i++) {
        internal::timer t;
        ans = algo.ppsp(queries);
        t.stop();
        if (i == 0) {
          printf("Warmup Trial: %f\n", t.total_time());
        } else {
          printf("Trial %d: %f\n", i, t.total_time());
          total_time += t.total_time();
        }
      }
      double average_time = total_time / NUM_ROUND;
      times[0].push_back(average_time);
      printf("Average time: %f\n", average_time);
      ofstream ofs("multi_ppsp.tsv", ios_base::app);
      ofs << average_time << '\t';
      ofs.close();
    }

    if (verify) {
      printf("Running verifier...\n");
      sequence<EdgeTy> v1_dist, v2_dist, v3_dist;
      double v1_time = 0, v2_time = 0, v3_time = 0;

      // bidirectional PPSP
      {
        internal_PPSP::Rho_Stepping verifier(G, true);
        double v1_total_time = 0;
        for (int i = 0; i <= NUM_ROUND; i++) {
          internal::timer t;
          v1_dist = internal_PPSP::run(verifier, queries);
          t.stop();
          if (i != 0) {
            v1_total_time += t.total_time();
          }
        }
        v1_time = v1_total_time / NUM_ROUND;
        times[1].push_back(v1_time);
        printf("PPSP average running time: %f\n", v1_time);
      }

      // regular SSSP
      {
        internal_SSSP::Rho_Stepping verifier(G);
        double v2_total_time = 0;
        for (int i = 0; i <= NUM_ROUND; i++) {
          internal::timer t;
          v2_dist = internal_SSSP::run_regular(verifier, queries);
          t.stop();
          if (i != 0) {
            v2_total_time += t.total_time();
          }
        }
        v2_time = v2_total_time / NUM_ROUND;
        times[2].push_back(v2_time);
        printf("Regular SSSP average running time: %f\n", v2_time);
      }

      // SSSP + vertex cover
      {
        internal_SSSP::Rho_Stepping verifier(G);
        double v3_total_time = 0;
        for (int i = 0; i <= NUM_ROUND; i++) {
          internal::timer t;
          v3_dist = internal_SSSP::run_vertex_cover(verifier, queries);
          t.stop();
          if (i != 0) {
            v3_total_time += t.total_time();
          }
        }
        v3_time = v3_total_time / NUM_ROUND;
        times[3].push_back(v3_time);
        printf("SSSP + VertexCover average running time: %f\n", v3_time);
      }

      assert(check_equal(v1_dist, v2_dist));
      assert(check_equal(v1_dist, v3_dist));
      assert(check_equal(ans, v1_dist));
      printf("Passed!\n");

      ofstream ofs("multi_ppsp.tsv", ios_base::app);
      ofs << v1_time << '\t' << v2_time << '\t' << v3_time << '\t';
      ofs.close();
    }

    ofstream ofs("multi_ppsp.tsv", ios_base::app);
    for (size_t k = 0; k < queries.size(); k++) {
      ofs << ans[k] << '\t';
    }
    ofs << endl;
    ofs.close();

    printf("\n");
  }

  ofstream ofs("multi_ppsp_geomean.tsv", ios_base::app);
  for(auto &vec: times) {
    ofs << geomean(vec) << '\t';
  }
  ofs << '\n';
  ofs.close();
}

int main(int argc, char *argv[]) {
  if (argc == 1) {
    fprintf(stderr,
            "Usage: %s [-i input_file] [-p parameter] [-w] [-s] [-v] [-a "
            "algorithm]\n"
            "Options:\n"
            "\t-i,\tinput file path\n"
            "\t-p,\tparameter(e.g. delta, rho)\n"
            "\t-w,\tweighted input graph\n"
            "\t-s,\tsymmetrized input graph\n"
            "\t-v,\tverify result\n"
            "\t-a,\talgorithm: [rho-stepping] [delta-stepping] "
            "[bellman-ford]\n",
            argv[0]);
    exit(EXIT_FAILURE);
  }
  char c;
  bool weighted = false;
  bool symmetrized = false;
  bool verify = false;
  string param;
  int algo = rho_stepping;
  char const *FILEPATH = nullptr;
  char const *QUERYPATH = "query.adj";
  while ((c = getopt(argc, argv, "i:p:a:q:wsv")) != -1) {
    switch (c) {
      case 'i':
        FILEPATH = optarg;
        break;
      case 'p':
        param = string(optarg);
        break;
      case 'a':
        if (!strcmp(optarg, "rho-stepping")) {
          algo = rho_stepping;
        } else if (!strcmp(optarg, "delta-stepping")) {
          algo = delta_stepping;
        } else if (!strcmp(optarg, "bellman-ford")) {
          algo = bellman_ford;
        } else {
          fprintf(stderr, "Error: Unknown algorithm %s\n", optarg);
          exit(EXIT_FAILURE);
        }
        break;
      case 'q':
        QUERYPATH = optarg;
        break;
      case 'w':
        weighted = true;
        break;
      case 's':
        symmetrized = true;
        break;
      case 'v':
        verify = true;
        break;
      default:
        fprintf(stderr, "Error: Unknown option %c\n", optopt);
        exit(EXIT_FAILURE);
    }
  }
  Graph G(weighted, symmetrized);

  printf("Reading graph...\n");
  G.read_graph(FILEPATH);
  if (!weighted) {
    printf("Generating edge weights...\n");
    G.generate_weight();
  }

  fprintf(stdout,
          "Running on %s: |V|=%zu, |E|=%zu, param=%s, num_src=%d, "
          "num_round=%d\n",
          FILEPATH, G.n, G.m, param.c_str(), NUM_SRC, NUM_ROUND);

  Graph Q(false, true);
  Q.read_graph(QUERYPATH);

  auto largest_cc = get_largest_cc(G);

  if (algo == rho_stepping) {
    size_t rho = 1 << 20;
    if (param != "") {
      rho = stoull(param);
    }
    Rho_Stepping solver(G, Q.n, rho);
    run(solver, G, verify, Q, largest_cc);
  } else if (algo == delta_stepping) {
    EdgeTy delta = 1 << 15;
    if (param != "") {
      if constexpr (is_integral_v<EdgeTy>) {
        delta = stoull(param);
      } else {
        delta = stod(param);
      }
    }
    Delta_Stepping solver(G, Q.n, delta);
    run(solver, G, verify, Q, largest_cc);
  } else if (algo == bellman_ford) {
    Bellman_Ford solver(G, Q.n);
    run(solver, G, verify, Q, largest_cc);
  }
  return 0;
}
