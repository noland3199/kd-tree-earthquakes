# k-d Tree Spatial Search on Live Earthquake Data

A from-scratch k-d tree in pure Python, applied to the live USGS earthquake
feed. It supports nearest-neighbor and radius queries, and it is benchmarked
against brute-force search, including the point where the tree stops helping.

Final project for COMPSCI X404.1, Data Structures and Algorithms,
UC Berkeley Extension (Fall 2026).

![Global earthquake catalog](fig1_catalog.png)

## What it does

- Pulls every M2.5+ earthquake from the past 30 days from the
  [USGS GeoJSON feed](https://earthquake.usgs.gov/earthquakes/feed/v1.0/geojson.php)
- Builds a k-d tree over the event locations (longitude, latitude)
- Answers two query types:
  - **Nearest neighbor:** the closest event to any point
  - **Radius search:** every event within a given distance of a point
- Uses radius search to pull the aftershock cluster around the largest
  recent event in a region
- Benchmarks both query types against brute-force search

## How it works

**Construction.** Each level of the tree splits the remaining points at the
median along one axis, alternating between longitude and latitude. Because
the split is always at the median, the tree stays balanced, with depth
O(log n). This implementation sorts the points at every level, so building
the tree costs O(n log² n). Replacing the sort with a linear-time median
selection would bring it down to O(n log n).

**Pruning.** The speedup comes from skipping whole regions of space:

- *Nearest neighbor:* search the side of each split that contains the query
  first. Only cross to the other side if the distance to the splitting line
  is smaller than the best distance found so far. If it isn't, nothing on
  the far side can be closer.
- *Radius search:* cross to the far side only if the splitting line lies
  within the search radius.

Distances are compared as squared Euclidean distance. The square root is
skipped because it doesn't change which distance is smaller.

![k-d tree partition over Alaska](fig2_partition.png)

The partition adapts to the data: splits are dense along the Aleutian arc,
where events cluster, and sparse over empty regions.

## Results

*From a run on December 7, 2026. The feed is live, so your numbers will
differ.*

### Isolating an aftershock cluster

The largest event in the Alaska window was an **M5.4, 121 km south of
Unalaska**. A 2.0° radius search returned **85 events** and visited only
**125 of 534 nodes (23%)**. The other 77% of the tree was never examined.

![Radius query around the mainshock](fig3_declustering.png)

### Query cost as the catalog grows

Radius queries (2.0°), averaged over 300 random query locations:

| Events | k-d tree (ms) | Brute force (ms) | Speedup |
|------:|------:|------:|------:|
| 100 | 0.006 | 0.015 | 2.4× |
| 250 | 0.007 | 0.036 | 4.9× |
| 500 | 0.009 | 0.071 | 8.1× |
| 1,000 | 0.011 | 0.141 | 12.3× |
| 2,000 | 0.013 | 0.292 | 22.7× |

Brute force grows linearly with the catalog. The k-d tree stays nearly
flat, so the gap widens as the data grows.

![Benchmark against brute force](fig4_benchmark.png)

### Where the tree stops helping

k-d trees are known to lose their advantage in higher dimensions. This test
measures where that happens: nearest-neighbor queries on 2,000 uniformly
random points as the number of dimensions increases.

| Dimensions | k-d tree (ms) | Brute force (ms) | Speedup |
|------:|------:|------:|------:|
| 2 | 0.013 | 1.075 | 81.4× |
| 4 | 0.050 | 1.518 | 30.3× |
| 6 | 0.224 | 1.937 | 8.7× |
| 8 | 0.791 | 2.310 | 2.9× |
| 12 | 3.326 | 3.109 | 0.93× |
| 16 | 4.544 | 3.990 | 0.88× |
| 24 | 6.163 | 5.544 | 0.90× |

![Cost versus dimensionality](fig5_dimensions.png)

The tree falls behind brute force between 8 and 12 dimensions. That matches
a common rule of thumb: a k-d tree needs roughly n ≫ 2ᵏ points to prune
well, and log₂(2,000) ≈ 11. As dimensions increase, the distance to the
splitting line is almost never smaller than the best distance found, so the
pruning test fails, the search visits nearly every node, and the tree's
overhead makes it slower than a plain scan.

## Methodology notes and limitations

- **Benchmark queries are not points from the tree.** A query that matches
  a stored point finds a neighbor at distance zero, prunes almost
  everything, and overstates the speedup. All benchmark queries are drawn
  at random instead.
- **Query locations are spread uniformly, but earthquakes are not.** Many
  benchmark queries land in empty regions, where pruning is easy. Queries
  placed inside dense clusters would show a smaller speedup.
- **Coordinates are treated as a flat plane.** Distances are in degrees,
  not kilometers. A degree of longitude shrinks toward the poles (about 40%
  shorter at the Aleutians' latitude), so the 2.0° search "circle" is
  narrower east-west on the ground than north-south. Projecting the
  coordinates or using great-circle (haversine) distance would fix this.
- **No wraparound at ±180° longitude.** Two events on either side of the
  antimeridian are treated as far apart. The western Aleutians cross it, so
  a production version would need to handle this.

## Run it

```bash
pip install -r requirements.txt
python kdtree.py    # small worked example with expected outputs
python demo.py      # fetches live USGS data, writes the five figures, prints the results
```

`draw_example.py` draws a small example tree using `ucxdsa`, the course's
data structures package. `kdtree.py` and `demo.py` don't need it.

## Files

| File | Purpose |
|---|---|
| `kdtree.py` | The k-d tree: construction, nearest neighbor, radius search |
| `demo.py` | Live data, figures, and benchmarks |
| `draw_example.py` | Diagram of a six-point example tree |
| `requirements.txt` | `matplotlib`, `ucxdsa` |
