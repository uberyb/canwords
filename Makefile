CXX ?= g++
CXXFLAGS ?= -O3 -Wall
CXXFLAGS += -std=c++20

.PHONY: all clean
all: bin/canwords bin/mcanwords bin/smallwords

bin:
	mkdir -p $@

bin/canwords: src/canwords.cc src/wordarith.h | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@

bin/mcanwords: src/canwords.cc src/wordarith.h | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DMULTITHREADING_ENABLED -pthread $< -o $@

bin/smallwords: src/smallwords.cc | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -pthread $< -o $@

clean:
	rm -f bin/canwords bin/mcanwords bin/smallwords
