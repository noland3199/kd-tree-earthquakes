# -*- coding: utf-8 -*-
"""
Created on Mon Nov  2 20:23:26 2026

@author: naber
"""

import math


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


if __name__ == "__main__":
    points = [(2, 3), (5, 4), (9, 6), (4, 7), (8, 1), (7, 2)]
    tree = KDTree(points)

    print(tree.nearest((9, 2)))                 # expect (8, 1)
    print(tree.nodes_visited, "of", len(points))

    print(tree.within_radius((5, 4), 3))