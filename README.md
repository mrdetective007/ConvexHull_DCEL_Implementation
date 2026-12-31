# Convex decomposition of polygons

C++ program that splits a simple polygon into convex polygons. It implements Algorithm 1 of Fernández, Cánovas and Pelegrín, "Algorithms for the decomposition of a polygon into convex polygons", EJOR 2000 ([doi:10.1016/S0377-2217(99)00033-8](https://doi.org/10.1016/S0377-2217(99)00033-8)), on a doubly connected edge list (DCEL), then merges neighbouring pieces where the result stays convex.

Despite the repository name, it does not compute a convex hull.

Course project at BITS Pilani by Khushil Kataria, Rahil Amish Sanghavi, Jeet Shah and Luv Ghilothia.

![Decomposition of a 1,000-vertex polygon](Code/images/input-1000.png)

## Run

```bash
cd Code
g++ -std=c++17 -O2 main.cpp -o main
./main                     # reads input.txt, writes output.txt and merge.txt
python3 visualization.py   # plots the result
```

`input.txt` holds the number of vertices, then one `x y` pair per line. `output.txt` has the pieces before merging and `merge.txt` the pieces after. `generator.py` makes random polygons.

The committed 3,200-vertex input gives 2,262 pieces before merging and 1,696 after. Run times for 5 to 5,000 vertices are in `Code/mainpage.h` (5,000 vertices: 6.7 s on average). The worst case is O(n³).
