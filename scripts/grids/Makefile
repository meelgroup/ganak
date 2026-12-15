CXXFLAGS ?= -O3 -std=c++20
TOOLS = latin_core bands oriented stripes

.PHONY: all test clean
all: $(TOOLS)

$(TOOLS): %: %.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

bands: latin_core.cpp
oriented: bands.cpp latin_core.cpp

test: all
	python3 validate_grids.py
	python3 validate_lists.py
	python3 validate_stripes.py

clean:
	rm -f $(TOOLS)
