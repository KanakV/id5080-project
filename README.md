# Namma Graph: Bengaluru vs Chennai road networks

![Edge betweenness of the Bengaluru and Chennai drive networks](docs/poster_figure.png)

*Length-weighted edge betweenness on the OpenStreetMap drive networks of Bengaluru (155k nodes) and
Chennai (69k nodes). Redder = more shortest routes pass through the segment.*

ID5080 Complex Networks course project (IIT Madras, Nov 2026). We built each city's drivable road
network from OpenStreetMap (intersections = nodes, road segments = edges) and asked which is better.
**[Read the full report (PDF)](https://drive.google.com/file/d/1ASaYOiz9pIVkhZ15BURUZvTIr5ODgUPX/view?usp=sharing)**; its LaTeX source is in [`report/`](report/main.tex).

## Answer

| Measure | Bengaluru vs Chennai | Better |
|---|---|---|
| Centrality concentration | top-10 betweenness 0.060 vs 0.100 | Bengaluru |
| Degree assortativity | r = −0.015 vs −0.013 | tie |
| Hub-to-hub | median min cut 21 vs 9; resistance/km 0.051 vs 0.063 | Bengaluru |
| Robustness | attack R 0.044 vs 0.038; random tie | Bengaluru (narrow) |
| Road-closure detours | mean ratio 1.107 vs 1.126 | Bengaluru (narrow) |
| Emergency services | police Gini 0.53 vs 0.59; fire worst 12.7 vs 9.7 km | split |
| Pursuit–evasion | capture 64% vs 76% (not significant) | none |

Both networks are sparse, hub-free lattices that fail through their corridors. Bengaluru comes out
better on most measures, but margins are small and part of Chennai's deficit is geography (coastline,
few river crossings), not planning.

## Team and code
Each member's work is in its own folder, with its own
README that says what it does, how to run it and what it found. Every folder runs on its own:
`cd` into it and follow its README.

| Folder | Member | What it does |
|---|---|---|
| [`kanak/`](kanak/README.md) | Kanak Varma | OSM download pipeline, data cleaning and profiling, degree-2 root causes, arterial backbone, emergency-service (police, fire) network-Voronoi coverage |
| [`omkar/`](omkar/README.md) | Omkar Atkuri | Robustness under random failure and targeted attack; path structure, spatial layout and growth over time |
| [`sathyanand/`](sathyanand/README.md) | S Sathyanand | Betweenness, closeness, PageRank and eigenvector centrality, normalised for comparison across the two cities |
| [`aakash/`](aakash/README.md) | Aakash Rajan | Degree assortativity (global and local) and hub-to-hub bottlenecks |
| [`jayvardhan/`](jayvardhan/README.md) | Jayvardhan More | Scotland Yard pursuit–evasion simulation on the game board, model networks and both cities |
| [`shubhkarman/`](shubhkarman/README.md) | Shubhkarman Singh Sandhu | Modularity communities and detours; thermal-conduction influence of junctions |

## Setup

```bash
pip install -r requirements.txt
```

`jayvardhan/` also needs `flask` (see its `requirements.txt`). The road graphs are downloaded
from OpenStreetMap by `kanak/tools/fetch_namma.py` (`data/` and `*.graphml` are git-ignored
because they are large and regenerable). Map data © OpenStreetMap contributors (ODbL).
