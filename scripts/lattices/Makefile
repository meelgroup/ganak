CXXFLAGS ?= -O3 -std=c++20
TOOLS = order_opt fast residual antichain_bound cross_bounds

.PHONY: all test clean
all: $(TOOLS)

$(TOOLS): %: %.cpp
	$(CXX) $(CXXFLAGS) $< -lgmpxx -lgmp -o $@
order_opt fast: residual.cpp
cross_bounds: fast.cpp residual.cpp

test: all
	python3 test_lattice.py

clean:
	rm -f $(TOOLS)
