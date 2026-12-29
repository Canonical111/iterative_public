CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -Wpedantic
LDLIBS = -lmpfr -lgmpxx -lgmp

torus-ineq: check.cpp interval.hpp characters.hpp tail.hpp continuum.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) check.cpp -o $@ $(LDFLAGS) $(LDLIBS)

.PHONY: clean
clean:
	$(RM) torus-ineq torus-controls


torus-controls: tests/control.cpp interval.hpp characters.hpp continuum.hpp tail.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)


.PHONY: test
test: torus-ineq torus-controls
	./torus-controls
	python3 -B tests/test_independent.py -v
