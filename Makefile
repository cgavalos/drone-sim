.PHONY: clean all csv test format

SRC_FILES=$(wildcard src/*.cpp)
INCLUDE_FILES=$(wildcard include/*.hpp)
FLAGS=-O0 -g -Wall -Wextra -Wpedantic -Werror -Iinclude -O3
CXX=clang++

all:
	cmake -S . -B build -G Ninja
	cmake --build build
	./build/sim

fast: build/sim
	./build/sim

emcc:
	emcmake cmake -B emcc-build -DEMSCRIPTEN=ON
	cmake --build emcc-build
	cd emcc-build && python3 -m http.server

demo: build/demo
	./build/demo

build/demo:
	mkdir -p build
	$(CXX) $(FLAGS) src/demo.cpp -o build/demo

build/sim: $(SRC_FILES) $(INCLUDE_FILES)
	mkdir -p build
	$(CXX) $(FLAGS) -I/usr/include/eigen3 -lSDL3 src/sim.cpp -o build/_sim
	@mv build/_sim build/sim

clean:
	rm -r build emcc-build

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