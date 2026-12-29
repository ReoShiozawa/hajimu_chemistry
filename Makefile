HAJIMU ?= ../../../jp/nihongo
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17
TARGET := hajimu_chemistry.hjp
ifeq ($(shell uname -s),Darwin)
BOOST_PREFIX ?= /opt/homebrew/opt/boost
CXXFLAGS += -isystem $(BOOST_PREFIX)/include
endif
.PHONY: all test
all: $(TARGET)
$(TARGET): plugin.cpp $(wildcard *.hpp *.h) Makefile
	$(CXX) $(CXXFLAGS) -I. -fPIC -shared plugin.cpp $(LDLIBS) -o $@
test: all
	python3 tests/regression.py "$(HAJIMU)"
