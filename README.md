# Complex-Network-2023
Complex Network 2023

A MATLAB script to explore a random network: centrality indices, multilayer and temporal networks, graph partitioning.

## Start

Put `tnode_centralities.m` and `erdrey.m` in the same folder, open that folder in MATLAB and run:

```matlab
tnode_centralities
```

Answer the questions in the Command Window and choose from the menu. The menu and the comments are in Italian. Tested in MATLAB R2026b, no toolbox needed.

## Centrality indices

Degree, Closeness, Betweenness, Eigenvector, PageRank, Exp Subgraph, Resolvent and Katz. Color Plots shows all eight side by side.

The clip shows the starting network, the eight indices in this order, then Color Plots.

![A random network, its most important nodes according to eight indices, then all the indices side by side](clips/indices.gif)

## Multilayer and temporal networks

Each layer is a plane. Solid lines are links inside a layer, dashed lines join the copies of the same node, red nodes are the most important ones, empty nodes have no links in that layer. Type the number of a layer to highlight it.

The clip shows three transport networks, then four random layers, then a temporal network with five instants.

![Three transport networks, four random layers and five instants of a temporal network, drawn as stacked planes](clips/layers.gif)

## Hubs, partitioning, quadrature, properties

Hub e Authority (HITS), Fiedler (two groups and the cut edges), Quadratura (Gauss and Gauss-Radau bounds) and Proprietà (connected, tree, bipartite, incidence matrix, Laplacian), in this order in the clip.

![Hubs and authorities, two groups with the cut edges, Gauss and Gauss-Radau bounds, properties of the network](clips/others.gif)
