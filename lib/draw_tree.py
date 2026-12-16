#!/usr/bin/env python3
"""Draw a Newick tree (e.g. from FastME) as PNG and SVG with matplotlib.
  draw_tree.py TREE.nwk OUT_PREFIX [--title TEXT]
Tips whose name starts with 'Q_' (query reads) are drawn in blue, 'H_' (database hits) in orange."""
import argparse, re, sys

def parse_newick(txt):
    """-> nodes: list of dicts {name, length, children, parent}; root index 0 is created last, returned as root id"""
    txt = re.sub(r"\s+", "", txt.strip())
    if not txt.endswith(";"): txt += ";"
    nodes = []
    def new(parent):
        nodes.append({"name": "", "length": 0.0, "children": [], "parent": parent}); return len(nodes) - 1
    root = new(None); cur = root; i = 0; n = len(txt)
    while i < n:
        ch = txt[i]
        if ch == "(":
            c = new(cur); nodes[cur]["children"].append(c); cur = c; i += 1
        elif ch == ",":
            cur = nodes[cur]["parent"]; c = new(cur); nodes[cur]["children"].append(c); cur = c; i += 1
        elif ch == ")":
            cur = nodes[cur]["parent"]; i += 1
        elif ch == ";":
            break
        elif ch == ":":
            j = i + 1
            while j < n and txt[j] not in ",();": j += 1
            try: nodes[cur]["length"] = max(0.0, float(txt[i + 1:j]))   # negative branch lengths (NJ/ME) -> 0
            except ValueError: pass
            i = j
        else:
            j = i
            if ch == "'":
                j = txt.index("'", i + 1) + 1; nodes[cur]["name"] = txt[i + 1:j - 1]
            else:
                while j < n and txt[j] not in ":,();": j += 1
                nodes[cur]["name"] = txt[i:j]
            i = j
    return nodes, root

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tree"); ap.add_argument("prefix"); ap.add_argument("--title", default="")
    ap.add_argument("--xlabel", default="substitutions / site"); ap.add_argument("--note", default="", help="text under the legend, e.g. the order of the merged support values")
    a = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    nodes, root = parse_newick(open(a.tree).read())
    # iterative traversal: x = distance from the root, y = tip order
    order, stack = [], [root]
    while stack:
        v = stack.pop(); order.append(v); stack.extend(reversed(nodes[v]["children"]))
    for v in order:
        p = nodes[v]["parent"]; nodes[v]["x"] = (nodes[p]["x"] if p is not None else 0.0) + nodes[v]["length"]
    tips = [v for v in order if not nodes[v]["children"]]
    for k, v in enumerate(tips): nodes[v]["y"] = float(k)
    for v in reversed(order):
        if nodes[v]["children"]:
            ys = [nodes[c]["y"] for c in nodes[v]["children"]]; nodes[v]["y"] = (min(ys) + max(ys)) / 2
    if max(nodes[v]["x"] for v in tips) == 0:           # no branch lengths: cladogram by depth
        depth = {root: 0}
        for v in order:
            for c in nodes[v]["children"]: depth[c] = depth[v] + 1
        md = max(depth.values())
        for v in order: nodes[v]["x"] = float(depth[v] if nodes[v]["children"] else md)
    segs = []
    for v in order:
        ch = nodes[v]["children"]
        if not ch: continue
        ys = [nodes[c]["y"] for c in ch]
        segs.append([(nodes[v]["x"], min(ys)), (nodes[v]["x"], max(ys))])          # vertical bar
        for c in ch: segs.append([(nodes[v]["x"], nodes[c]["y"]), (nodes[c]["x"], nodes[c]["y"])])   # horizontal
    nt = len(tips)
    fig_h = min(max(4.0, 0.16 * nt + 1.5), 200.0)
    fig, ax = plt.subplots(figsize=(11, fig_h))
    ax.add_collection(LineCollection(segs, colors="#444444", linewidths=0.8))
    xmax = max(nodes[v]["x"] for v in tips) or 1.0
    fs = 7 if nt <= 80 else (5 if nt <= 300 else 3.5)
    show_labels = nt <= 1500
    for v in tips:
        nm = nodes[v]["name"]
        col = "#1f5fbf" if nm.startswith("Q_") else ("#d9730d" if nm.startswith("H_") else "#222222")
        ax.plot([nodes[v]["x"]], [nodes[v]["y"]], "o", ms=2.5 if nt <= 300 else 1.5, color=col)
        if show_labels: ax.text(nodes[v]["x"] + xmax * 0.01, nodes[v]["y"], nm, va="center", fontsize=fs, color=col)
    if nt <= 300:                                       # bootstrap support (percent) on the inner nodes
        for v in order:
            nm = nodes[v]["name"]
            if nodes[v]["children"] and nodes[v]["parent"] is not None and re.fullmatch(r"\d+(\.\d+)?|[0-9X-]{3}(/[0-9X-]{3})+", nm or ""):
                ax.text(nodes[v]["x"], nodes[v]["y"], nm, ha="right", va="bottom", fontsize=max(fs - (2.5 if "/" in nm else 1.5), 3), color="#777777")
    ax.set_xlim(-xmax * 0.02, xmax * (1.9 if show_labels else 1.05)); ax.set_ylim(-1, nt)
    ax.invert_yaxis(); ax.set_yticks([]); ax.set_xlabel(a.xlabel)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.plot([], [], "o", color="#1f5fbf", label="query reads (Q_)"); ax.plot([], [], "o", color="#d9730d", label="database hits (H_)")
    ax.legend(loc="lower right", fontsize=8, frameon=False)
    if a.note: ax.text(0.99, 0.02 + 0.05 * (1 if True else 0), a.note, transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="#555555", wrap=True)
    ax.set_title(a.title or "tree", fontsize=10)
    fig.tight_layout()
    fig.savefig(a.prefix + ".png", dpi=150); fig.savefig(a.prefix + ".svg")
    print(nt)

if __name__ == "__main__":
    main()
