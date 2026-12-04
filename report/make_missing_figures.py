"""Rebuild the report figures missing from every branch, plus shrink oversized PNGs.
Game panels: drawn from jayvardhan/'s own input files and sy_sim.py default model params."""
import sys, random, numpy as np, networkx as nx, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from PIL import Image
S, OUT = sys.argv[1], sys.argv[2]
BG, EDGE, NODE, LINE = "#080b16", "#e8392f", "#ffd23f", "#17130a"   # game palette (static/index.html)

def read_edges(p):
    E = np.loadtxt(p, delimiter=",", dtype=np.int64, ndmin=2); return E

def draw(G, pos, fname, node_size):
    fig, ax = plt.subplots(figsize=(4, 4), dpi=200); fig.patch.set_facecolor(BG); ax.set_facecolor(BG)
    segs = [(pos[u], pos[v]) for u, v in G.edges()]
    ax.add_collection(LineCollection(segs, colors=EDGE, linewidths=0.9 if node_size else 0.15))
    if node_size:
        xy = np.array([pos[n] for n in G.nodes()])
        ax.scatter(xy[:, 0], xy[:, 1], s=node_size, c=NODE, edgecolors=LINE, linewidths=0.4, zorder=3)
    ax.autoscale(); ax.set_aspect("equal"); ax.axis("off")
    fig.savefig(f"{OUT}/{fname}", facecolor=BG, bbox_inches="tight", pad_inches=0.05); plt.close(fig)

# (a) board: real station positions (pixels, y down)
nodes = np.genfromtxt(f"{S}/board_nodes.csv", delimiter=",", names=True)
pos = {int(r["label"]): (r["x_px"], -r["y_px"]) for r in nodes}
G = nx.Graph(); G.add_edges_from(map(tuple, read_edges(f"{S}/board_edges.csv").tolist()))
draw(G, pos, "game_scotland_yard.png", 10)

# (b-d) model graphs with sy_sim.py defaults (n=199; ER <k>=3.31; WS k=4 p=0.1; BA m=2), seed 1
rng = random.Random(1000)
n = 199
for _ in range(200):
    G = nx.gnp_random_graph(n, 3.31 / (n - 1), seed=rng.randrange(2**31))
    if nx.is_connected(G): break
else:
    G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
draw(G, nx.spring_layout(G, seed=1), "game_er.png", 10)
G = nx.connected_watts_strogatz_graph(n, 4, 0.1, tries=200, seed=1)
draw(G, nx.circular_layout(G), "game_ws.png", 10)
G = nx.barabasi_albert_graph(n, 2, seed=1)
draw(G, nx.kamada_kawai_layout(G), "game_power_law.png", 10)

# (e-f) whole cities at true coordinates
for city, fn in [("bengaluru", "game_bengaluru.png"), ("chennai", "game_chennai.png")]:
    xy = np.loadtxt(f"{S}/{city}_city_{city}_nodes.csv", delimiter=",")
    E = read_edges(f"{S}/{city}_city_{city}_edges.csv")
    P = {int(i): (x, y) for i, x, y in xy}
    fig, ax = plt.subplots(figsize=(4, 4), dpi=250); fig.patch.set_facecolor(BG); ax.set_facecolor(BG)
    ax.add_collection(LineCollection([(P[u], P[v]) for u, v in E], colors=EDGE, linewidths=0.12))
    ax.autoscale(); ax.set_aspect(1 / np.cos(np.radians(np.mean(xy[:, 2])))); ax.axis("off")
    fig.savefig(f"{OUT}/{fn}", facecolor=BG, bbox_inches="tight", pad_inches=0.05); plt.close(fig)

# toy betweenness figure: two clusters joined through corridor junction B; C is the busiest crossroads
T = nx.Graph()
left = ["a1", "a2", "a3", "a4", "C"]; right = ["d1", "d2", "d3", "d4", "d5"]
T.add_edges_from([("a1","a2"),("a2","C"),("C","a1"),("C","a3"),("C","a4"),("a3","a4"),("a2","a3"),
                  ("C","B"),("a4","B"),
                  ("B","d1"),("d1","d2"),("d2","d3"),("d3","d1"),("d3","d4"),("d4","d5"),("d5","d2")])
pos = {"a1":(0,1.6),"a2":(0.2,0.2),"a3":(1.1,-0.6),"a4":(1.9,0.4),"C":(1.0,0.9),"B":(2.9,0.5),
       "d1":(3.9,0.7),"d2":(4.6,1.5),"d3":(4.5,-0.2),"d4":(5.5,-0.4),"d5":(5.6,1.2)}
bc = nx.betweenness_centrality(T)
fig, axs = plt.subplots(1, 3, figsize=(10, 2.8), dpi=200)
def panel(ax, H, title, removed=None):
    ax.set_title(title, fontsize=10)
    nx.draw_networkx_edges(H, pos, ax=ax, edge_color="#888", width=1.2)
    cmap = plt.cm.YlOrRd
    nx.draw_networkx_nodes(H, pos, ax=ax, node_size=[200 + 1400 * bc[v] for v in H],
                           node_color=[bc[v] for v in H], cmap=cmap, vmin=0, vmax=max(bc.values()),
                           edgecolors="#333", linewidths=0.8)
    nx.draw_networkx_labels(H, pos, ax=ax, labels={v: v for v in ("B", "C") if v in H}, font_size=9, font_weight="bold")
    if removed:
        x, y = pos[removed]; ax.scatter([x], [y], marker="x", s=220, c="black", linewidths=2.5, zorder=5)
        ax.text(x, y - 0.45, f"{removed} removed", ha="center", fontsize=8)
    ncc = nx.number_connected_components(H)
    ax.text(0.5, -0.06, "1 component" if ncc == 1 else f"{ncc} components (split)", transform=ax.transAxes,
            ha="center", fontsize=9, color="#1a7f37" if ncc == 1 else "#c62828")
    ax.set_xlim(-0.5, 6.1); ax.set_ylim(-1.2, 2.1); ax.axis("off")
panel(axs[0], T, f"(a) betweenness: B={bc['B']:.2f}, C={bc['C']:.2f}\ndegree: B={T.degree('B')}, C={T.degree('C')}")
H = T.copy(); H.remove_node("C"); panel(axs[1], H, "(b) degree attack: remove C\n(most roads)", "C")
H = T.copy(); H.remove_node("B"); panel(axs[2], H, "(c) betweenness attack: remove B\n(most shortest routes)", "B")
fig.tight_layout(); fig.savefig(f"{OUT}/betweenness_flow.png", facecolor="white"); plt.close(fig)
print("bc", {k: round(v, 3) for k, v in bc.items()}, "deg", dict(T.degree()))

# shrink oversized PNGs (Overleaf compile time); 2400 px wide is >400 dpi at the printed size
import glob, os
for p in glob.glob(f"{OUT}/*.png"):
    im = Image.open(p)
    if im.width > 2400:
        im.resize((2400, round(im.height * 2400 / im.width)), Image.LANCZOS).save(p, optimize=True)
    print(os.path.basename(p), Image.open(p).size, round(os.path.getsize(p) / 1e6, 2), "MB")
