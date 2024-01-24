#define FLOAT
#include "astar.h"

#include <fstream>
#include <functional>
#include <numeric>
#include <sstream>

#include "connectivity.h"
#include "dijkstra2.h"
// #include "dijkstra.h"
using namespace std;
using namespace parlay;

constexpr int NUM_SRC = 5;
constexpr int NUM_ROUND = 5;

sequence<double> read_coords(char const *filename, size_t n) {
  auto chars = chars_from_file(string(filename));
  auto tokens_seq = tokens(chars);
  ostringstream oss;
  oss << tokens_seq[0];
  auto header = oss.str();

  string default_header = "pbbs_sequencePoint";
  // pbbs_sequencePoint_${dim}_d
  assert(header.substr(0, default_header.size()) == default_header);
  size_t dim = stoull(header.substr(default_header.size(),
                                    header.size() - default_header.size() - 1));
  assert(tokens_seq.size() == dim * n + 1);

  sequence<double> coords(n * dim);
  parallel_for(0, n, [&](size_t i) {
    for (size_t j = 0; j < dim; ++j) {
      coords[i * dim + j] = chars_to_double(tokens_seq[dim * i + j + 1]);
    }
  });
  return coords;
}

template <class Algo>
void run(Algo &algo, const Graph &G, const sequence<NodeId> &largest_cc,
         bool verify) {
  size_t m = largest_cc.size();
  for (int v = 0; v < NUM_SRC; v++) {
    NodeId s = largest_cc[hash32(v) % m];
    NodeId t = largest_cc[hash32(s) % m];
    printf("source %d: %-10d\tdestination %d: %-10d\n", v, s, v, t);
    EdgeTy dist;
    double total_time = 0;
    for (int i = 0; i <= NUM_ROUND; i++) {
      internal::timer tm;
      dist = algo.astar(s, t);
      tm.stop();
      if (i == 0) {
        printf("Warmup Round: %f\n", tm.total_time());
      } else {
        printf("Round %d: %f\n", i, tm.total_time());
        total_time += tm.total_time();
      }
    }
    double average_time = total_time / NUM_ROUND;
    printf("Average time: %f\n", average_time);

    ofstream ofs("astar.tsv", ios_base::app);
    ofs << average_time << '\t' << s << '\t' << t << '\t' << dist << '\n';
    ofs.close();

    if (verify) {
      printf("Running verifier...\n");
      verifier(s, t, G, dist);
    }
    printf("\n");
  }
}

int main(int argc, char *argv[]) {
  if (argc == 1) {
    fprintf(stderr,
            "Usage: %s [-i input_file] [-c coordinates] [-p parameter] [-w] "
            "[-s] [-v] [-a algorithm]\n"
            "Options:\n"
            "\t-i,\tinput file path\n"
            "\t-c,\tcoordinate file path\n"
            "\t-p,\tparameter(e.g. delta, rho)\n"
            "\t-w,\tweighted input graph\n"
            "\t-s,\tsymmetrized input graph\n"
            "\t-v,\tverify result\n"
            "\t-a,\talgorithm: [rho-stepping] [delta-stepping] [bellman-ford]\n"
            "\t-b,\tuse bidirectional search\n",
            argv[0]);
    exit(EXIT_FAILURE);
  }
  char c;
  bool weighted = false;
  bool symmetrized = false;
  bool verify = false;
  bool bidirection = false;
  string param;
  int algo = rho_stepping;
  char const *FILEPATH = nullptr;
  char const *COORDPATH = nullptr;
  while ((c = getopt(argc, argv, "i:c:p:a:wsvb")) != -1) {
    switch (c) {
      case 'i':
        FILEPATH = optarg;
        break;
      case 'c':
        COORDPATH = optarg;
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
      case 'w':
        weighted = true;
        break;
      case 's':
        symmetrized = true;
        break;
      case 'v':
        verify = true;
        break;
      case 'b':
        bidirection = true;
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

  sequence<double> coords = read_coords(COORDPATH, G.n);

  fprintf(stdout,
          "Running on %s: |V|=%zu, |E|=%zu, param=%s, num_src=%d, "
          "num_round=%d\n",
          FILEPATH, G.n, G.m, param.c_str(), NUM_SRC, NUM_ROUND);

  auto largest_cc = get_largest_cc(G);

  if (algo == rho_stepping) {
    size_t rho = 1 << 20;
    if (param != "") {
      rho = stoull(param);
    }
    Rho_Stepping solver(G, coords, bidirection, rho);
    run(solver, G, largest_cc, verify);
  } else if (algo == delta_stepping) {
    EdgeTy delta = 1 << 15;
    if (param != "") {
      if constexpr (is_integral_v<EdgeTy>) {
        delta = stoull(param);
      } else {
        delta = stod(param);
      }
    }
    Delta_Stepping solver(G, coords, bidirection, delta);
    run(solver, G, largest_cc, verify);
  } else if (algo == bellman_ford) {
    Bellman_Ford solver(G, coords, bidirection);
    run(solver, G, largest_cc, verify);
  }
  return 0;
}
