ifdef GCC
CC = g++
else
CC = clang++
endif

CPPFLAGS = -std=c++17 -Wall -Wextra -Werror

INCLUDE_PATH = -Iparlaylib/include/

ifdef CILKPLUS
CC = clang++
CPPFLAGS += -DPARLAY_CILKPLUS -DCILK -fcilkplus
else ifdef OPENCILK
CPPFLAGS += -DPARLAY_OPENCILK -DCILK -fopencilk
else ifdef SERIAL
CPPFLAGS += -DPARLAY_SEQUENTIAL
else
CPPFLAGS += -pthread
endif

ifdef DEBUG
CC = g++
CPPFLAGS += -DDEBUG -Og
else ifdef PERF
CC = g++
CPPFLAGS += -Og -mcx16 -march=native -g
else ifdef MEMCHECK
CPPFLAGS += -Og -mcx16 -DPARLAY_SEQUENTIAL
else
CPPFLAGS += -O3 -mcx16 -march=native
endif

ifdef STDALLOC
CPPFLAGS += -DPARLAY_USE_STD_ALLOC
endif

ifdef FLOAT
CPPFLAGS += -DFLOAT
endif

ifdef OSM
CPPFLAGS += -DOSM
endif

ifdef PREPROCESS
CPPFLAGS += -DPREPROCESS
endif

DEPS = dijkstra.h graph.h utils.h

all: sssp ppsp astar multi_ppsp ppsp_test

sssp:	sssp.cc sssp.h $(DEPS)
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) sssp.cc -o sssp

ppsp:	ppsp.cc ppsp.h $(DEPS) dijkstra2.h
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) ppsp.cc -o ppsp

astar:	astar.cc astar.h $(DEPS) dijkstra2.h
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) astar.cc -o astar

multi_ppsp:	multi_ppsp.cc multi_ppsp.h verifier.h connectivity.h $(DEPS)
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) multi_ppsp.cc -o multi_ppsp

ppsp_test:	ppsp_test.cc sssp.h ppsp.h astar.h $(DEPS) 
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) ppsp_test.cc -o ppsp_test

clean:
	rm sssp ppsp
