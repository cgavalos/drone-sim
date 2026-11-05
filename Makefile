.PHONY: clean all

all: build
	./sim

build: sim
	clang++ -O0 -Wall -Wextra -Wpedantic -Werror sim.cpp -o sim

clean:
	rm sim

csv: build
	./sim > top.csv
	/opt/miniconda3/envs/drone-sim/bin/python viz.py