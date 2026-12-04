# Pebble sets in convex polygons: triangulations, extra points and multiple covers

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24810199

Paper: `main.tex`, `main.pdf`. Scripts: `code/`.

A pebble set in a convex n-gon is a set of n-2 interior points such that the interior of every triangle spanned by
three vertices contains exactly one of them. Iga and Maddox (Discrete Comput. Geom. 38 (2007)) characterized the chambers
that can hold such a point and asked several questions in their last section. The paper shows the following.

- Pebble sets correspond to the triangulations of a dual n-gon whose triangles are edge supports of chambers. Core
  points correspond to interior triangles, which gives a product formula for pebble sets with prescribed core points.
- If more points are allowed, a polygon with at least seven vertices still forces n-2. The configurations for n <= 6
  are listed.
- If points on a triangle's boundary count with weight t, only pebble sets remain unless t = 1/2. For t = 1/2 the
  configurations correspond to dissections into triangles and marked quadrilaterals.
- For k points per triangle, the paper describes every solution in a pentagon. Minimal double covers need not split
  into two pebble sets.

The characterization of viable chambers, the peripheral pebble sets and the one-core count are due to Iga and Maddox.

The scripts in `code/` use only the Python standard library and exact rational arithmetic. Run them from `code/`; each
writes the output stored in the matching `.out` file.

- `pebble_enum.py`: the strata of the diagonal arrangement and the extra-point counts. This includes the cases n = 5, 6
  that the proof of Theorem 1.2 uses.
- `pebble_half.py`: boundary weight 1/2.
- `bijection_check.py`: pebble sets against triangulations of the dual polygon.
- `half_dissection_check.py`: weight-1/2 configurations against dissections.
- `pebble_kfold.py`: k-fold covers of a pentagon.
- `double_split.py`: double covers that do not split into two pebble sets.
- `stress.py`: further concurrent hexagons, heptagons and an octagon.
- `core_counts.py`: pebble sets of the parabola n-gon by number of core points, and the weight-1/2 count (default n = 8:
  64 + 24z + z^2 and 281).

`CREDITS.md` lists the results of others that the paper uses.
