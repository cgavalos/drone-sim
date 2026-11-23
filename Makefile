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

test:
	mkdir -p build
	c++ src/test.cpp -Iinclude -o build/test -Wall -Werror -Wextra -Wpedantic
	./build/test