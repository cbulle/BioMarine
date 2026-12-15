"""Tests des algorithmes : exemples classiques de cours + comparaison à des versions naïves."""
import itertools
import math

import numpy as np
import pytest

from biomarine import align, distance, diversity, kmer, ordination, phylo


# ---------------- Alignement ----------------
def naive_nw_score(a, b, match, mismatch, gap):
    """Version textbook en triple boucle, pour vérifier la version vectorisée."""
    H = np.zeros((len(a) + 1, len(b) + 1))
    H[:, 0] = gap * np.arange(len(a) + 1)
    H[0, :] = gap * np.arange(len(b) + 1)
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            s = match if a[i - 1] == b[j - 1] else mismatch
            H[i, j] = max(H[i - 1, j - 1] + s, H[i - 1, j] + gap, H[i, j - 1] + gap)
    return H


def test_nw_wikipedia_example():
    # Exemple de la page Wikipédia Needleman-Wunsch : score optimal = 0
    aln = align.needleman_wunsch("GATTACA", "GCATGCG", match=1, mismatch=-1, gap=-1)
    assert aln.score == 0
    assert aln.a.replace("-", "") == "GATTACA" and aln.b.replace("-", "") == "GCATGCG"


@pytest.mark.parametrize("seed", range(20))
def test_vectorised_matrix_equals_naive(seed):
    rng = np.random.default_rng(seed)
    a = "".join(rng.choice(list("ACGT"), rng.integers(1, 40)))
    b = "".join(rng.choice(list("ACGT"), rng.integers(1, 40)))
    H = align.score_matrix(a, b, 1, -1, -2)
    assert np.allclose(H, naive_nw_score(a, b, 1, -1, -2))


@pytest.mark.parametrize("seed", range(20))
def test_traceback_score_is_consistent(seed):
    """Le score recalculé à partir de l'alignement rendu doit égaler le score optimal."""
    rng = np.random.default_rng(100 + seed)
    a = "".join(rng.choice(list("ACGT"), 30))
    b = "".join(rng.choice(list("ACGT"), 25))
    aln = align.needleman_wunsch(a, b, match=1, mismatch=-1, gap=-2)
    rescored = sum(-2 if "-" in (x, y) else (1 if x == y else -1) for x, y in zip(aln.a, aln.b))
    assert rescored == aln.score


def test_smith_waterman_wikipedia_example():
    aln = align.smith_waterman("TGTTACGG", "GGTTGACTA", match=3, mismatch=-3, gap=-2)
    assert aln.score == 13
    assert (aln.a, aln.b) == ("GTT-AC", "GTTGAC")


def test_identical_sequences():
    s = "ACGTACGTTTGACCA"
    aln = align.needleman_wunsch(s, s)
    assert aln.identity == 100 and aln.gaps == 0


def test_reverse_complement():
    assert align.reverse_complement("AACG") == "CGTT"


# ---------------- k-mers ----------------
def test_kmer_indexing():
    v = kmer.kmer_vector("GAT", k=3)
    assert v[2 * 16 + 0 * 4 + 3] == 1 and v.sum() == 1
    assert kmer.kmer_vector("ACGTA", k=2).sum() == 4        # L - k + 1


# ---------------- Distances ----------------
def test_jukes_cantor():
    assert distance.jukes_cantor(0) == 0
    assert distance.jukes_cantor(0.75) == math.inf
    assert distance.jukes_cantor(0.1) == pytest.approx(0.107326, abs=1e-6)
    assert distance.jukes_cantor(0.1) > 0.1                   # corrige les mutations cachées


def test_p_distance_ignores_gaps():
    assert distance.p_distance("AC-T", "AGGT") == pytest.approx(1 / 3)


# ---------------- Phylogénie ----------------
def patristic(root):
    """Distances le long de l'arbre entre toutes les paires de feuilles."""
    paths = {}
    def rec(n, path):
        path = path + [(id(n), n.length)]
        if n.is_leaf:
            paths[n.name] = path
        for c in n.children:
            rec(c, path)
    rec(root, [])
    def d(x, y):
        px, py = paths[x], paths[y]
        k = 0
        while k < min(len(px), len(py)) and px[k][0] == py[k][0]:
            k += 1
        return sum(l for _, l in px[k:]) + sum(l for _, l in py[k:])
    return d


def test_nj_wikipedia_example():
    # Exemple Wikipédia (Neighbor joining) : distances additives -> arbre exact
    names = list("abcde")
    D = np.array([[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7],
                  [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], float)
    tree = phylo.neighbor_joining(D, names)
    d = patristic(tree)
    for i, j in itertools.combinations(range(5), 2):
        assert d(names[i], names[j]) == pytest.approx(D[i, j])
    assert sorted(l.name for l in tree.leaves()) == names


def test_nj_recovers_random_additive_tree():
    rng = np.random.default_rng(1)
    # arbre aléatoire : on fusionne des groupes au hasard avec des longueurs aléatoires
    nodes = [phylo.Node(f"t{i}", length=rng.uniform(0.1, 1)) for i in range(12)]
    while len(nodes) > 1:
        a, b = rng.choice(len(nodes), 2, replace=False)
        new = phylo.Node(children=[nodes[a], nodes[b]], length=rng.uniform(0.1, 1))
        nodes = [n for k, n in enumerate(nodes) if k not in (a, b)] + [new]
    names = [f"t{i}" for i in range(12)]
    d = patristic(nodes[0])
    D = np.array([[d(x, y) if x != y else 0 for y in names] for x in names])
    d2 = patristic(phylo.neighbor_joining(D, names))
    for x, y in itertools.combinations(names, 2):
        assert d2(x, y) == pytest.approx(d(x, y))


def test_upgma_ultrametric():
    names = list("ABCD")
    D = np.array([[0, 2, 6, 6], [2, 0, 6, 6], [6, 6, 0, 4], [6, 6, 4, 0]], float)
    tree = phylo.upgma(D, names)
    d = patristic(tree)
    assert d("A", "B") == pytest.approx(2) and d("A", "C") == pytest.approx(6)
    assert tree.to_newick().endswith(";")


# ---------------- Diversité ----------------
def test_diversity_even_community():
    c = [10] * 8
    assert diversity.shannon(c) == pytest.approx(math.log(8))
    assert diversity.pielou(c) == pytest.approx(1)
    assert diversity.simpson(c) == pytest.approx(1 - 1 / 8)
    assert diversity.hill_numbers(c)["D1"] == pytest.approx(8)


def test_chao1_and_good():
    c = [1, 1, 1, 2, 5, 10]          # F1 = 3, F2 = 1
    assert diversity.chao1(c) == pytest.approx(6 + 9 / 2)
    assert diversity.goods_coverage(c) == pytest.approx(1 - 3 / 20)


def test_rarefaction_bounds():
    c = np.array([50, 20, 5, 1, 1])
    r = diversity.rarefaction_curve(c, [1, 77])
    assert r[0] == pytest.approx(1)          # 1 lecture -> 1 taxon exactement
    assert r[1] == pytest.approx(5)          # toutes les lectures -> S


def test_rarefaction_matches_simulation():
    c = np.array([40, 30, 10, 5, 3, 2, 1, 1])
    pool = np.repeat(np.arange(len(c)), c)
    rng = np.random.default_rng(0)
    sim = np.mean([len(set(rng.choice(pool, 20, replace=False))) for _ in range(4000)])
    assert diversity.rarefaction_curve(c, [20])[0] == pytest.approx(sim, abs=0.05)


# ---------------- PCoA ----------------
def test_pcoa_recovers_euclidean_distances():
    X = np.random.default_rng(3).normal(size=(30, 3))
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    res = ordination.pcoa(D, k=3)
    Y = res["coords"]
    D2 = np.linalg.norm(Y[:, None] - Y[None], axis=2)
    assert np.allclose(D, D2, atol=1e-8)
    assert res["explained"].sum() == pytest.approx(1)
