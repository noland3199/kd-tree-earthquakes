# -*- coding: utf-8 -*-
"""
Created on Tue Nov  3 18:20:36 2026

@author: naber
"""

import json
import math
import time
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

# Slide palette: dark background, light ink.
BG = "#000000"
INK = "#FFFFFF"
MUTED = "#6E6E6E"
POINT = "#4A9EBF"
SPLIT_X = "#E05252"
SPLIT_Y = "#A05CC4"
HIT = "#4ADE80"
QUERY = "#FACC15"

# k-d tree Implementation

class KDNode:
# A single node: one k-dimensional point and the axis it splits on.

    def __init__(self, point, axis, left=None, right=None):
        self.point = point
        self.axis = axis
        self.left = left
        self.right = right


class KDTree:
# A k-d tree supporting nearest-neighbor and radius search.

    def __init__(self, points):
        self.k = len(points[0]) if points else 0
        self.nodes_visited = 0
        self.root = self._build(list(points), depth=0)

    # construction

    def _build(self, points, depth):
        if not points:
            return None

        axis = depth % self.k

        points.sort(key=lambda p: p[axis])
        mid = len(points) // 2

        return KDNode(
            point=points[mid],
            axis=axis,
            left=self._build(points[:mid], depth + 1),
            right=self._build(points[mid + 1:], depth + 1),
        )

    # distance

    def _squared_distance(self, a, b):
    # Squared Euclidean distance. Skipping the sqrt is safe because we only ever compare distances.
        return sum((a[i] - b[i]) ** 2 for i in range(self.k))

    # nearest neighbor

    def nearest(self, query):
        self.nodes_visited = 0
        best = self._nearest(self.root, query, None, math.inf)
        return best[0] if best else None

    def _nearest(self, node, query, best_point, best_dist):
        if node is None:
            return (best_point, best_dist)

        self.nodes_visited += 1

        dist = self._squared_distance(query, node.point)
        if dist < best_dist:
            best_point, best_dist = node.point, dist

        axis = node.axis
        gap = query[axis] - node.point[axis]
        near, far = (node.left, node.right) if gap < 0 else (node.right, node.left)

        best_point, best_dist = self._nearest(near, query, best_point, best_dist)

        if gap * gap < best_dist:
            best_point, best_dist = self._nearest(far, query, best_point, best_dist)

        return (best_point, best_dist)

    # range search

    def within_radius(self, query, radius):
        self.nodes_visited = 0
        results = []
        self._within_radius(self.root, query, radius, results)
        return results

    def _within_radius(self, node, query, radius, results):
        if node is None:
            return

        self.nodes_visited += 1

        if self._squared_distance(query, node.point) <= radius ** 2:
            results.append(node.point)

        axis = node.axis
        gap = query[axis] - node.point[axis]
        near, far = (node.left, node.right) if gap < 0 else (node.right, node.left)

        self._within_radius(near, query, radius, results)

        if abs(gap) <= radius:
            self._within_radius(far, query, radius, results)

# data

FEED = "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/2.5_month.geojson"

def load_catalog(url=FEED):
    # Fetch the USGS feed and return (points, records)
    # points  : list of (lon, lat) tuples, the k-d tree input
    # records : parallel list of dicts with magnitude and place name

    with urllib.request.urlopen(url, timeout=30) as response:
        data = json.load(response)

    points, records = [], []
    for feature in data["features"]:
        lon, lat = feature["geometry"]["coordinates"][:2]
        props = feature["properties"]
        if props.get("mag") is None:
            continue
        points.append((lon, lat))
        records.append({"mag": props["mag"], "place": props["place"]})

    return points, records



# plot helpers

def dark_axes(figsize=(11, 6)):
    fig, ax = plt.subplots(figsize=figsize, facecolor=BG)
    ax.set_facecolor(BG)
    for spine in ax.spines.values():
        spine.set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.title.set_color(INK)
    return fig, ax


def collect_splits(node, bounds, depth=0, max_depth=6, out=None):
    # Walk the tree and record each split segment, clipped to its parent region.
    # bounds is (xmin, xmax, ymin, ymax) for the region this node owns.
    
    if out is None:
        out = []
    if node is None or depth > max_depth:
        return out

    xmin, xmax, ymin, ymax = bounds
    x, y = node.point

    if node.axis == 0:
        out.append(((x, x), (ymin, ymax), depth))
        collect_splits(node.left, (xmin, x, ymin, ymax), depth + 1, max_depth, out)
        collect_splits(node.right, (x, xmax, ymin, ymax), depth + 1, max_depth, out)
    else:
        out.append(((xmin, xmax), (y, y), depth))
        collect_splits(node.left, (xmin, xmax, ymin, y), depth + 1, max_depth, out)
        collect_splits(node.right, (xmin, xmax, y, ymax), depth + 1, max_depth, out)

    return out


def save(fig, name):
    fig.savefig(name, dpi=160, facecolor=BG, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {name}")



# figures

def figure_catalog(points):
    # The raw catalog, so clustering along plate boundaries is the point.
    fig, ax = dark_axes((12, 6))
    ax.scatter([p[0] for p in points], [p[1] for p in points],
               s=7, c=POINT, alpha=0.75, linewidths=0)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_title(f"{len(points):,} earthquakes, M2.5+, past 30 days", fontsize=13, pad=12)
    save(fig, "fig1_catalog.png")


def figure_partition(points, region):
    # k-d tree splits overlaid on a regional subset.
    xmin, xmax, ymin, ymax = region
    subset = [p for p in points if xmin <= p[0] <= xmax and ymin <= p[1] <= ymax]
    tree = KDTree(subset)

    fig, ax = dark_axes((13, 7))
    ax.set_aspect("equal", adjustable="box")
    for (xs, ys, depth) in collect_splits(tree.root, region, max_depth=5):
        colour = SPLIT_X if xs[0] == xs[1] else SPLIT_Y
        ax.plot(xs, ys, color=colour, linewidth=max(0.4, 1.8 - 0.26 * depth), alpha=0.85)

    ax.scatter([p[0] for p in subset], [p[1] for p in subset],
               s=22, c=POINT, alpha=0.9, linewidths=0, zorder=3)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_title(f"the tree partitions space to match the data  ({len(subset)} events, first 6 levels)",
                 fontsize=12, pad=12)
    save(fig, "fig2_partition.png")
    return tree, subset


def figure_declustering(points, records, region):
    # Radius query around the largest event in the region.
    xmin, xmax, ymin, ymax = region
    pairs = [(p, r) for p, r in zip(points, records)
             if xmin <= p[0] <= xmax and ymin <= p[1] <= ymax]
    subset = [p for p, _ in pairs]
    tree = KDTree(subset)

    main_point, main_record = max(pairs, key=lambda pr: pr[1]["mag"])
    radius = 2.0

    found = tree.within_radius(main_point, radius)
    visited = tree.nodes_visited
    total = len(subset)

    fig, ax = dark_axes((13, 7))
    # Equal aspect, or the radius circle renders as an ellipse and the
    # "inside / outside" reading of the picture stops being obvious.
    ax.set_aspect("equal", adjustable="box")
    for (xs, ys, depth) in collect_splits(tree.root, region, max_depth=4):
        colour = SPLIT_X if xs[0] == xs[1] else SPLIT_Y
        ax.plot(xs, ys, color=colour, linewidth=0.7, alpha=0.3)

    found_set = set(found)
    rest = [p for p in subset if p not in found_set]
    ax.scatter([p[0] for p in rest], [p[1] for p in rest],
               s=18, c=MUTED, alpha=0.5, linewidths=0, zorder=2)
    ax.scatter([p[0] for p in found], [p[1] for p in found],
               s=34, c=HIT, alpha=0.95, linewidths=0, zorder=3)
    ax.scatter([main_point[0]], [main_point[1]],
               s=210, marker="*", c=QUERY, zorder=5, edgecolors=BG, linewidths=0.8)

    ax.add_patch(Circle(main_point, radius, fill=False,
                        edgecolor=QUERY, linewidth=1.6, linestyle="--", zorder=4))

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_title(f"M{main_record['mag']} mainshock: {len(found)} events within {radius}°",
                 fontsize=13, pad=12)
    ax.text(0.015, 0.975, f"nodes visited: {visited:,} of {total:,}",
            transform=ax.transAxes, va="top", ha="left",
            fontsize=15, color=QUERY, fontweight="bold")
    save(fig, "fig3_declustering.png")

    return {"mag": main_record["mag"], "place": main_record["place"],
            "found": len(found), "visited": visited, "total": total,
            "radius": radius}


def brute_force_radius(points, query, radius):
    r2 = radius ** 2
    return [p for p in points
            if (p[0] - query[0]) ** 2 + (p[1] - query[1]) ** 2 <= r2]


def figure_benchmark(points, trials=300):
    # Timed comparison: k-d tree vs brute force, as the catalog grows.
    import random
    random.seed(11)

    sizes, kd_times, bf_times = [], [], []

    # Query locations must NOT be points already in the tree. Querying an
    # existing point finds itself at distance zero, which prunes everything
    # and reports a speedup the structure has not earned.
    queries = [(random.uniform(-180, 180), random.uniform(-60, 70))
               for _ in range(trials)]

    for n in [100, 250, 500, 1000, 2000]:
        if n > len(points):
            break
        subset = points[:n]
        tree = KDTree(subset)

        start = time.perf_counter()
        for q in queries:
            tree.within_radius(q, 2.0)
        kd_times.append((time.perf_counter() - start) / trials * 1000)

        start = time.perf_counter()
        for q in queries:
            brute_force_radius(subset, q, 2.0)
        bf_times.append((time.perf_counter() - start) / trials * 1000)

        sizes.append(n)

    fig, ax = dark_axes((9, 5.5))
    ax.plot(sizes, bf_times, "o-", color=SPLIT_X, linewidth=2, label="brute force")
    ax.plot(sizes, kd_times, "o-", color=HIT, linewidth=2, label="k-d tree")
    ax.set_xlabel("catalog size (events)")
    ax.set_ylabel("milliseconds per query")
    ax.set_title("radius query cost as the catalog grows", fontsize=13, pad=12)
    legend = ax.legend(facecolor=BG, edgecolor=MUTED, labelcolor=INK, fontsize=11)
    legend.get_frame().set_alpha(0.9)
    save(fig, "fig4_benchmark.png")

    return list(zip(sizes, kd_times, bf_times))


def figure_dimensions(trials=120):
    # Curse of dimensionality: the crossover where pruning stops paying off.
    import random
    random.seed(7)

    n = 2000
    dims, kd_times, bf_times = [], [], []

    for k in [2, 4, 6, 8, 12, 16, 24]:
        pts = [tuple(random.random() for _ in range(k)) for _ in range(n)]
        tree = KDTree(pts)
        # Fresh random queries, not points already in the tree.
        queries = [tuple(random.random() for _ in range(k)) for _ in range(trials)]

        start = time.perf_counter()
        for q in queries:
            tree.nearest(q)
        kd_times.append((time.perf_counter() - start) / trials * 1000)

        start = time.perf_counter()
        for q in queries:
            min(pts, key=lambda p: sum((p[i] - q[i]) ** 2 for i in range(k)))
        bf_times.append((time.perf_counter() - start) / trials * 1000)

        dims.append(k)

    fig, ax = dark_axes((9, 5.5))
    ax.plot(dims, bf_times, "o-", color=SPLIT_X, linewidth=2, label="brute force")
    ax.plot(dims, kd_times, "o-", color=HIT, linewidth=2, label="k-d tree")
    ax.set_xlabel("dimensions (k)")
    ax.set_ylabel("milliseconds per query")
    ax.set_title(f"nearest-neighbor cost vs dimensionality  (n = {n:,})", fontsize=13, pad=12)
    legend = ax.legend(facecolor=BG, edgecolor=MUTED, labelcolor=INK, fontsize=11)
    legend.get_frame().set_alpha(0.9)
    save(fig, "fig5_dimensions.png")

    return list(zip(dims, kd_times, bf_times))


def main():
    print("fetching USGS catalog...")
    points, records = load_catalog()
    print(f"  {len(points):,} events\n")

    # Longitude / latitude window over Alaska and the Aleutians.
    region = (-175.0, -130.0, 50.0, 72.0)

    print("figures:")
    figure_catalog(points)
    figure_partition(points, region)
    summary = figure_declustering(points, records, region)
    bench = figure_benchmark(points)
    dims = figure_dimensions()

    print("\nnumbers for the slides")
    print("-" * 52)
    print(f"catalog               {len(points):,} events, M2.5+, 30 days")
    print(f"mainshock             M{summary['mag']}  {summary['place']}")
    print(f"within {summary['radius']}deg           {summary['found']} events")
    print(f"nodes visited         {summary['visited']:,} of {summary['total']:,} "
          f"({100 * summary['visited'] / summary['total']:.0f}%)")
    print()
    print(f"{'n':>6}  {'k-d (ms)':>10}  {'brute (ms)':>11}  {'speedup':>8}")
    for n, kd, bf in bench:
        print(f"{n:>6}  {kd:>10.3f}  {bf:>11.3f}  {bf / kd:>7.1f}x")
    print()
    print(f"{'dims':>6}  {'k-d (ms)':>10}  {'brute (ms)':>11}  {'speedup':>8}")
    for k, kd, bf in dims:
        print(f"{k:>6}  {kd:>10.3f}  {bf:>11.3f}  {bf / kd:>7.2f}x")


if __name__ == "__main__":
    main()