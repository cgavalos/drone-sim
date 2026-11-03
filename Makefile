all: compile
	./sim

compile: sim
	clang++ -O0 -Wall -Wextra -Wpedantic sim.cpp -o sim