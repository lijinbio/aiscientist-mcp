"""How search_passages ranks passages: by meaning and by words, at most three passages per paper.

Three rankings of the passages, each cut at ``DEPTH``: the embedding (cosine to the query), BM25 over the
query's own words, and BM25 over the caller's ``terms``, kept apart so the caller's topic words cannot drown
the query's own. They are merged by reciprocal rank (sum of 1 / (60 + rank)), so a passage near the top of
any list comes up and one high on several comes first. The merged list then gives three passages for each
one the embedding's own ranking gives (``DENSE_EVERY``), so the embedding's best stay near the top. When the
query names a gene the corpus has, the passages that name it are ranked among themselves and come first.
At most ``MAX_PER_PAPER`` passages of one paper are returned, so one long paper cannot fill the answer.

This is the ranking of the literature server's ``search_corpus`` (``aiscientist_mcp.literature.corpus``),
which AiScientist's own corpus search used before it. On the RetiGene corpus (RCHENLAB/AiScientist #152,
item 7: the 32 graded questions of #66 and the 24 genes of the haploinsufficiency reference, ten passages per
question) it found 3.81 answering passages per question where the cosine ranking found 1.94, and a passage
of each gene's curated evidence for 24 of 24 genes where cosine found 8.
"""

from __future__ import annotations

import math
from typing import Any

from .corpus import Term, TextIndex, fold, gene_symbols, is_gene

RRF_K = 60
DEPTH = 200  # each ranking is cut here before the merge
DENSE_EVERY = 3
MAX_PER_PAPER = 3

# Words a query is made of that say nothing about its topic (the literature server's list).
STOPWORDS = frozenset([
    "a", "about", "above", "after", "again", "against", "all", "also", "am", "an", "and", "any", "are", "as", "at",
    "be", "because", "been", "before", "being", "below", "between", "both", "but", "by", "can", "could", "did",
    "do", "does", "doing", "down", "during", "each", "either", "few", "for", "from", "further", "had", "has",
    "have", "having", "he", "her", "here", "hers", "how", "i", "if", "in", "into", "is", "it", "its", "itself",
    "just", "know", "known", "me", "might", "more", "most", "much", "must", "my", "no", "nor", "not", "now", "of",
    "off", "on", "once", "only", "or", "other", "our", "out", "over", "own", "per", "please", "same", "she",
    "should", "so", "some", "such", "tell", "than", "that", "the", "their", "them", "then", "there", "these",
    "they", "this", "those", "through", "to", "too", "under", "until", "up", "us", "very", "was", "we", "were",
    "what", "when", "where", "whether", "which", "while", "who", "whom", "whose", "why", "will", "with", "within",
    "would", "you", "your", "describe", "explain", "list", "give", "show", "find", "role", "reported", "report",
    "reports", "paper", "papers", "study", "studies", "use", "used", "using", "uses", "mean", "means", "meaning",
    "follow", "followed", "help", "typical", "typically", "usually", "common", "commonly", "main"
])  # fmt: skip


def query_terms(query: str, known: frozenset[str] | None = None) -> list[Term]:
    """The terms a query gives by itself: its gene symbols, and its other words of three letters or more
    that are not stop words."""
    import re

    genes = [g for g in gene_symbols(fold(query)) if is_gene(g, known)]
    out = [Term(g, "gene", source="query") for g in genes]
    gl = {g.lower() for g in genes}
    seen: set[str] = set()
    for w in re.findall(r"[a-z0-9]+(?:-[a-z0-9]+)*", fold(query).lower()):
        if len(w) >= 3 and w not in STOPWORDS and w not in gl and w not in seen and not w.isdigit():
            seen.add(w)
            out.append(Term(w, "word", source="query"))
    return out


class WordIndex(TextIndex):
    """The passages' texts in TextIndex's views, with each passage's length in words, for BM25. Building it
    takes a few seconds for the 39,563 RetiGene passages; a term's counts are kept once found."""

    def __init__(self, texts):
        super().__init__(texts)
        text, starts = self._views["case"]
        ends = [*starts[1:], len(text) + 1]
        self.doc_len = [max(1, len(text[a : b - 1].split())) for a, b in zip(starts, ends, strict=True)]
        self.avg_len = sum(self.doc_len) / self.n if self.n else 1.0
        self._memo: dict[tuple[str, str, str], dict[int, int]] = {}

    def counts(self, term: Term) -> dict[int, int]:
        key = (term.kind, term.text, term.pattern)
        if key not in self._memo:
            self._memo[key] = super().counts(term)
        return self._memo[key]

    def bm25(self, terms: list[Term], k1: float = 1.2, b: float = 0.75) -> dict[int, float]:
        """Okapi BM25 of each passage for ``terms`` (passages scoring 0 left out)."""
        scores: dict[int, float] = {}
        for t in terms:
            tf = self.counts(t)
            if not tf:
                continue
            idf = math.log(1 + (self.n - len(tf) + 0.5) / (len(tf) + 0.5))
            for d, f in tf.items():
                norm = f + k1 * (1 - b + b * self.doc_len[d] / self.avg_len)
                scores[d] = scores.get(d, 0.0) + idf * f * (k1 + 1) / norm
        return scores


def _interleave(first: list[int], second: list[int], ratio: int) -> list[int]:
    """``ratio`` items of ``first``, then one of ``second``, in turn, each item once."""
    out: list[int] = []
    seen: set[int] = set()
    a, b = iter(first), iter(second)
    live = True
    while live:
        live = False
        for src, n in ((a, ratio), (b, 1)):
            for _ in range(n):
                for d in src:
                    if d not in seen:
                        seen.add(d)
                        out.append(d)
                        live = True
                        break
    return out


def _tier(cos: Any, index: WordIndex, groups: list[list[Term]], pool: set[int] | None) -> list[int]:
    """One part of the corpus (all of it when ``pool`` is None), ranked: the merged rankings, with the
    embedding's own order interleaved."""
    import numpy as np

    if pool is not None:
        cand = np.asarray(sorted(pool), dtype=int)
        if not len(cand):
            return []
        dense = cand[np.argsort(-cos[cand], kind="stable")][:DEPTH].tolist()
    else:
        dense = np.argsort(-cos, kind="stable")[:DEPTH].tolist()
    fused: dict[int, float] = {}
    for rank, d in enumerate(dense):
        fused[int(d)] = fused.get(int(d), 0.0) + 1.0 / (RRF_K + rank + 1)
    for group in groups:
        lex = index.bm25(group)
        if pool is not None:
            lex = {d: v for d, v in lex.items() if d in pool}
        for rank, d in enumerate(sorted(lex, key=lambda d: (-lex[d], d))[:DEPTH]):
            fused[d] = fused.get(d, 0.0) + 1.0 / (RRF_K + rank + 1)
    merged = sorted(fused, key=lambda d: (-fused[d], d))
    return _interleave(merged, [int(d) for d in dense], DENSE_EVERY)


def rank(cos: Any, index: WordIndex, terms: list[Term], pool: set[int] | None = None) -> list[int]:
    """Passage indexes, best first, within ``pool`` (all passages when None). ``terms``: the query's own
    (``source="query"``) and the caller's; a term no passage holds is left out."""
    live = [t for t in terms if index.counts(t)]
    own = [t for t in live if t.source == "query"]
    other = [t for t in live if t.source != "query"]
    groups = [g for g in (own, other) if g]
    genes = [t for t in own if t.kind == "gene"]
    named: set[int] = set()
    for t in genes:
        named.update(index.counts(t))
    if pool is not None:
        named &= pool
    if not named:
        return _tier(cos, index, groups, pool)
    rest = (pool if pool is not None else set(range(index.n))) - named
    return _tier(cos, index, groups, named) + _tier(cos, index, groups, rest)


def per_paper(order: list[int], pmid_of, k: int, cap: int = MAX_PER_PAPER) -> list[int]:
    """The first ``k`` of ``order`` with at most ``cap`` from one paper (``pmid_of(i)``)."""
    out: list[int] = []
    n: dict[str, int] = {}
    for i in order:
        p = pmid_of(i)
        if n.get(p, 0) < cap:
            n[p] = n.get(p, 0) + 1
            out.append(i)
            if len(out) >= k:
                break
    return out
