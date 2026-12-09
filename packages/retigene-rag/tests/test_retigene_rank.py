"""search_passages' ranking (rank.py) on a few made-up passages: the words lift a passage the embedding ranks
low, the embedding's best stays near the top, a gene the query names comes first, and one paper gives at most
three passages."""

import numpy as np
from aiscientist_mcp.retigene_rag.corpus import Term
from aiscientist_mcp.retigene_rag.rank import WordIndex, per_paper, query_terms, rank

TEXTS = [
    "Retinal imaging in a large cohort of patients.",  # 0: the embedding's favourite
    "Visual acuity and imaging of the retina in a cohort.",  # 1
    "Haploinsufficiency of PRPF31 causes retinitis pigmentosa.",  # 2: the answer, far by cosine
    "PAX6 is expressed in the developing lens.",  # 3
    "Lens development and the PAX6 gene in mice.",  # 4
    *[f"Filler passage {i} about clinical care." for i in range(20)],  # 5-24
]


def _cos(best: list[int]) -> np.ndarray:
    cos = np.linspace(0.5, 0.1, len(TEXTS))
    for k, i in enumerate(best):
        cos[i] = 0.9 - k * 0.01
    cos[2] = 0.0
    return cos


def test_query_terms_keep_genes_and_topic_words():
    got = [(t.text, t.kind) for t in query_terms("Which papers describe PRPF31 haploinsufficiency in the retina?")]
    assert got == [("PRPF31", "gene"), ("haploinsufficiency", "word"), ("retina", "word")]  # no stop words


def test_words_lift_a_passage_the_embedding_ranks_low():
    words = WordIndex(TEXTS)
    order = rank(_cos([0, 1]), words, query_terms("haploinsufficiency retinitis pigmentosa"))
    assert order.index(2) < 3 and order[:4].count(0) == 1  # the answer near the top, the embedding's best kept


def test_the_callers_terms_weigh_apart_from_the_query():
    words = WordIndex(TEXTS)
    plain = rank(_cos([0, 1]), words, query_terms("imaging cohort"))
    terms = [*query_terms("imaging cohort"), Term("haploinsufficien", "word", source="terms")]
    assert plain.index(2) > 3 and rank(_cos([0, 1]), words, terms).index(2) < 3
    absent = [*query_terms("imaging cohort"), Term("zebrafish", "word", source="terms")]
    assert rank(_cos([0, 1]), words, absent) == plain  # a term no passage holds changes nothing


def test_a_gene_the_query_names_comes_first():
    words = WordIndex(TEXTS)
    order = rank(_cos([0, 1]), words, query_terms("What does PAX6 do in the lens?"))
    assert set(order[:2]) == {3, 4}
    within = rank(_cos([0, 1]), words, query_terms("What does PAX6 do in the lens?"), pool={0, 1, 4})
    assert within[0] == 4 and set(within) <= {0, 1, 4}


def test_one_paper_gives_at_most_three_passages():
    pmid = {i: ("1" if i < 5 else str(i)) for i in range(10)}
    assert per_paper(list(range(10)), pmid.get, 5) == [0, 1, 2, 5, 6]
    assert per_paper(list(range(10)), pmid.get, 5, cap=1) == [0, 5, 6, 7, 8]
