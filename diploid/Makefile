.PHONY: all test
all: bridge.so partition.so forest.so

bridge.so: bridge.c
	$(CC) -O3 -march=native -ffast-math -shared -fPIC $< -o $@ -lm

partition.so: partition.cpp
	$(CXX) -std=c++17 -O3 -march=native -shared -fPIC $< -o $@

test: all
	uv run python -m pytest -q test_diploid.py test_tree.py test_general.py test_overlay.py test_known.py

forest.so: overlay.cpp
	$(CXX) -std=c++17 -O3 -march=native -shared -fPIC $< -o $@
