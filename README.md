Orionet 
====================== 

Orionet is a parallel graph library to process point to point shortest path queries. 

## Developing 

### Prerequisites
+ g++ or clang with C++17 features support (tested with g++ 13.2.1 and clang 14.0.6) on Linux machines.  
+ We use [ParlayLib](https://github.com/cmuparlay/parlaylib) to support fork-join parallelism and some parallel primitives. It is provided as a submodule in our repository.  

### Setting up 
Clone the library with submodule 
```shell
git clone --recurse-submodules https://github.com/ucrparlay/Orionet.git
cd Orionet/ 
```

Alternatively, you can first clone it and add the submodule 
```shell
git clone https://github.com/ucrparlay/Orionet.git
cd Orionet/ 
git submodule update --init --recursive 
```

### Building
A makefile is given in the repository, you can compile the code by: 
```shell
make 
```

## Usage

### Single Source Shortest Path
```shell
./sssp [-i input_file] [-p parameter] [-w] [-s] [-v] [-a algorithm] 
```
Options: 
* -i input graph file path 
* -p parameter(e.g. delta, rho) 
* -w weighted input graph 
* -s symmetrized input graph 
* -v verify result 
* -a algorithm: [rho-stepping] [delta-stepping] [bellman-ford] 

For example, if you want to run $\rho$-stepping on a symmetrized weighted graph INPUT_NAME, set
$\rho$=2000000, and use Dijkstra's algorithm to verify the result after the test, you can run: 
```shell
./sssp -i INPUT_NAME -p 2000000 -w -s -v -a rho-stepping
```

### Point to Point Shortest Path
```shell
./ppsp [-i input_file] [-p parameter] [-w] [-s] [-v] [-a algorithm] [-b]
```
Options:
* Same as above
* -b use bidirectional search

### A*
```shell
./astar [-i input_file] [-c coordinates] [-p parameter] [-w] [-s] [-v] [-a algorithm] [-b]
```
Options:
* Same as above
* -c coordinate file path

### Multiple Point to Point Shortest Path Queries
```shell
./multi_ppsp [-i input_file] [-p parameter] [-q query_file] [-w] [-s] [-v] [-a algorithm]
```
Options:
* Same as above
* -q query graph file path
  
The application will map the nodes of the query graph to random nodes in the input file, and run a PPSP query for every edge in the query graph.

## Supported Formats
### Graph Formats
The application can auto-detect the format of the input graph based on the suffix of the filename. Here is a list of supported graph formats: 
+ `.bin` The binary graph format from [GBBS](https://github.com/ParAlg/gbbs). 
+ `.adj` The adjacency graph format from [Problem Based Benchmark suite](http://www.cs.cmu.edu/~pbbs/benchmarks/graphIO.html). 
+ `.wsg` The weighted serialized pre-built graph format from [GAPBS](https://github.com/sbeamer/gapbs). 
+ `.gr` The galois graph file from [Galois](https://github.com/IntelligentSoftwareSystems/Galois). 
### Coordinate Formats
The application supports Problem Based Benchmark Suite geometry file format for coordinates in any dimension. 
+ `.pbbs` The geometry file format from [PBBS](https://www.cs.cmu.edu/~pbbs/benchmarks/geometryIO.html).

By default the application will use euclidean distance. To use spherical coordinates, compile using
```shell
make astar -DOSM=1
```

