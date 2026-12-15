r"""Reconstruction d'arbres phylogénétiques à partir d'une matrice de distances.

UPGMA (Sokal & Michener 1958) - regroupement hiérarchique « moyenne » :
  à chaque étape on fusionne les deux groupes les plus proches A et B, et la distance
  du nouveau groupe à un autre groupe C est la moyenne pondérée par les tailles :
      d(AB, C) = (|A|·d(A,C) + |B|·d(B,C)) / (|A| + |B|)
  Hypothèse forte : horloge moléculaire (toutes les lignées évoluent à la même vitesse),
  l'arbre obtenu est ultramétrique (toutes les feuilles à la même distance de la racine).

Neighbor-Joining (Saitou & Nei 1987) - pas d'hypothèse d'horloge :
  avec n groupes et r_i = somme_k d(i,k), on calcule la matrice
      Q(i,j) = (n-2)·d(i,j) - r_i - r_j
  et on relie la paire (i,j) qui minimise Q. Longueurs des branches vers le nouveau nœud u :
      δ(i,u) = d(i,j)/2 + (r_i - r_j) / (2(n-2))       δ(j,u) = d(i,j) - δ(i,u)
  puis  d(u,k) = (d(i,k) + d(j,k) - d(i,j)) / 2
  NJ retrouve l'arbre exact si les distances sont « additives » (elles le sont dans un arbre).
  L'arbre est non raciné : on l'enracine ici au milieu du plus long chemin (midpoint rooting).
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Node:
    name: str | None = None
    children: list["Node"] = field(default_factory=list)
    length: float = 0.0             # longueur de la branche vers le parent

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> list["Node"]:
        return [self] if self.is_leaf else [l for c in self.children for l in c.leaves()]

    def to_newick(self) -> str:
        """Format standard d'échange d'arbres : ((A:0.1,B:0.2):0.05,C:0.3);"""
        def rec(n):
            lab = n.name or ""
            if n.is_leaf:
                return f"{lab}:{max(n.length, 0):.5f}"
            return "(" + ",".join(rec(c) for c in n.children) + f"){lab}:{max(n.length, 0):.5f}"
        return rec(self).rsplit(":", 1)[0] + ";"


def _check(D, names):
    D = np.asarray(D, dtype=float)
    if D.shape[0] != D.shape[1] or D.shape[0] != len(names):
        raise ValueError("matrice carrée de la taille de la liste de noms attendue")
    if not np.allclose(D, D.T):
        raise ValueError("matrice non symétrique")
    return D.copy()


def upgma(D, names) -> Node:
    D = _check(D, names)
    nodes = [Node(n) for n in names]
    size = [1] * len(names)
    height = [0.0] * len(names)          # hauteur de chaque groupe (distance aux feuilles)
    np.fill_diagonal(D, np.inf)
    active = list(range(len(names)))
    while len(active) > 1:
        sub = D[np.ix_(active, active)]
        a, b = np.unravel_index(int(np.argmin(sub)), sub.shape)
        i, j = active[a], active[b]
        h = D[i, j] / 2
        nodes[i].length, nodes[j].length = h - height[i], h - height[j]
        new = Node(children=[nodes[i], nodes[j]])
        # la nouvelle ligne remplace la ligne i ; j est désactivé
        for k in active:
            if k not in (i, j):
                D[i, k] = D[k, i] = (size[i] * D[i, k] + size[j] * D[j, k]) / (size[i] + size[j])
        nodes[i], size[i], height[i] = new, size[i] + size[j], h
        active.remove(j)
    return nodes[active[0]]


def neighbor_joining(D, names) -> Node:
    D = _check(D, names)
    nodes = [Node(n) for n in names]
    active = list(range(len(names)))
    while len(active) > 2:
        n = len(active)
        sub = D[np.ix_(active, active)]
        r = sub.sum(axis=1)
        Q = (n - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        a, b = np.unravel_index(int(np.argmin(Q)), Q.shape)
        i, j = active[a], active[b]
        dij = D[i, j]
        li = dij / 2 + (r[a] - r[b]) / (2 * (n - 2))
        nodes[i].length, nodes[j].length = max(li, 0.0), max(dij - li, 0.0)
        new = Node(children=[nodes[i], nodes[j]])
        for k in active:
            if k not in (i, j):
                D[i, k] = D[k, i] = (D[i, k] + D[j, k] - dij) / 2
        nodes[i] = new
        active.remove(j)
    i, j = active                         # les 2 derniers groupes : une seule branche les relie
    nodes[i].length, nodes[j].length = 0.0, max(D[i, j], 0.0)
    return midpoint_root(Node(children=[nodes[i], nodes[j]]))


# ---------- enracinement au point milieu ----------
def _adjacency(root: Node):
    """Arbre -> graphe non orienté {noeud: [(voisin, longueur)]}."""
    adj = {}
    def rec(n):
        adj.setdefault(id(n), [])
        for c in n.children:
            adj.setdefault(id(c), [])
            adj[id(n)].append((c, c.length)); adj[id(c)].append((n, c.length))
            rec(c)
    rec(root)
    return adj


def _farthest(start: Node, adj):
    best, stack = (0.0, start, [start]), [(start, None, 0.0, [start])]
    while stack:
        node, parent, dist, path = stack.pop()
        if node.is_leaf and dist > best[0]:
            best = (dist, node, path)
        for nb, l in adj[id(node)]:
            if nb is not parent:
                stack.append((nb, node, dist + l, path + [nb]))
    return best


def midpoint_root(tree: Node) -> Node:
    """Place la racine au milieu du plus long chemin entre deux feuilles."""
    adj = _adjacency(tree)
    _, a, _ = _farthest(tree.leaves()[0], adj)
    total, _, path = _farthest(a, adj)
    half, acc = total / 2, 0.0
    for u, v in zip(path, path[1:]):
        l = next(L for nb, L in adj[id(u)] if nb is v)
        if acc + l >= half:
            return _reroot_on_edge(u, v, half - acc, l - (half - acc), adj)
        acc += l
    return tree


def _reroot_on_edge(u, v, lu, lv, adj) -> Node:
    def build(node, parent, length):
        kids = [build(nb, node, L) for nb, L in adj[id(node)] if nb is not parent]
        if len(kids) == 1:                 # nœud de degré 2 (ancienne racine) : on le fusionne
            kids[0].length += length
            return kids[0]
        return Node(node.name, kids, length)
    return Node(children=[build(u, v, lu), build(v, u, lv)])


# ---------- coordonnées pour dessiner l'arbre (cladogramme rectangulaire) ----------
def layout(root: Node):
    """Renvoie (feuilles [(nom, x, y)], segments [(x0,y0,x1,y1)]).
    x = distance cumulée depuis la racine, y = rang de la feuille (ou moyenne des enfants)."""
    leaves, segs, counter = [], [], [0]

    def rec(n, x0):
        x = x0 + (n.length if n is not root else 0.0)
        if n.is_leaf:
            y = counter[0]; counter[0] += 1
            leaves.append((n.name, x, y))
        else:
            ys = [rec(c, x) for c in n.children]
            y = sum(ys) / len(ys)
            segs.append((x, min(ys), x, max(ys)))          # trait vertical
        segs.append((x0, y, x, y))                         # branche horizontale
        return y

    rec(root, 0.0)
    return leaves, segs
