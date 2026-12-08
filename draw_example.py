# -*- coding: utf-8 -*-
"""
Created on Mon Nov  2 22:44:47 2026

@author: naber
"""

from dsa.tree import Tree, TreeNode
from dsa.draw import TreeDraw

# Build the k-d tree structure bottom-up.
# Labels are the points; the splitting axis gets added in PowerPoint.
leaf_23 = TreeNode("(2,3)")
leaf_47 = TreeNode("(4,7)")
leaf_81 = TreeNode("(8,1)")

node_54 = TreeNode("(5,4)", leaf_23, leaf_47)
node_96 = TreeNode("(9,6)", leaf_81, None)

root = TreeNode("(7,2)", node_54, node_96)

tree = Tree(root)

td = TreeDraw(tree)
td.set_figsize((8, 5))
td.save("kdtree_structure.png")
td.draw()