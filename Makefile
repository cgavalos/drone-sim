.PHONY: clean all csv test format

FLAGS=-O0 -g -Wall -Wextra -Wpedantic -Werror -Iinclude
CXX=clang++

all: build/test build/sim
	./build/sim

demo: build/demo
	./build/demo

build/demo:
	mkdir -p build
	$(CXX) $(FLAGS) src/demo.cpp -o build/demo

build/sim:
	mkdir -p build
	$(CXX) $(FLAGS) src/sim.cpp -o build/sim

clean:
	rm -r build

csv: build/demo
	./build/demo > util/top.csv
	cd util
	/opt/miniconda3/envs/drone-sim/bin/python viz.py

test: build/test
	./build/test

build/test:
	mkdir -p build
	$(CXX) $(FLAGS) src/test.cpp -o build/test

format:
	clang-format -i src/* include/*