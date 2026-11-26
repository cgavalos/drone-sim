.PHONY: clean format cmake server build

all: build

build:
	cmake --build build

format:
	clang-format -i src/* include/*

cmake:
	emcmake cmake -B build

server:
	cd build && python3 -m http.server

clean:
	rm -rf build

vertex:
	python util/to_c_strs.py shaders/vertex.glsl > include/vertex.hpp