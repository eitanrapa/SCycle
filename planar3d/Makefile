# planar3d: C++17 and a BLAS (Accelerate on macOS, any CBLAS elsewhere: make LIBS="-lopenblas -lpthread")
CXX      ?= c++
CXXFLAGS ?= -O3 -march=native
FLAGS     = $(CXXFLAGS) -std=c++17 -Wall -Wextra
ifeq ($(shell uname),Darwin)
FLAGS    += -DACCELERATE_NEW_LAPACK
LIBS     ?= -framework Accelerate
else
LIBS     ?= -lcblas -lpthread
endif

all: bin/planar3d bin/coulomb
tests: all bin/displacement bin/test_okada bin/test_elastic bin/test_rock bin/test_surface bin/test_oblique bin/test_2d

bin/planar3d bin/coulomb bin/test_elastic bin/test_rock bin/test_surface bin/test_oblique: elastic.hpp
bin/planar3d bin/test_rock: hmatrix.hpp rock.hpp
bin/planar3d bin/test_surface: hmatrix.hpp surface.hpp
bin/planar3d bin/test_oblique: hmatrix.hpp oblique.hpp
bin/%: %.cpp okada.hpp
	@mkdir -p bin
	$(CXX) $(FLAGS) $< -o $@ $(LIBS)

clean:
	rm -rf bin
.PHONY: all tests clean
