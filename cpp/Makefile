# Makefile

CXX = g++
CXXFLAGS = -std=c++11 -DNDEBUG -O3 -m64 -fopenmp -I${MKLROOT}/include -frounding-math
LDFLAGS = -L${MKLROOT}/lib/intel64 -Wl,--no-as-needed
LDLIBS = -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

TARGETS = lib_mkl lib_openblas

.PHONY: all lib_mkl lib_openblas clean

all: $(TARGETS)

lib_mkl: lib.cpp
	$(CXX) $(CXXFLAGS) -shared -fPIC $< -o ../lib/lib_mkl.so $(LDFLAGS) $(LDLIBS)

lib_openblas: lib.cpp
	$(CXX) -O3 -shared -fPIC $< -o ../lib/lib_openblas.so -L/opt/openblas/lib -I/opt/openblas/include -lopenblas -frounding-math

clean:
	rm -f $(TARGETS) *.o *.so
