# Graphs with few negative eigenvalues

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

Every graph has a list of eigenvalues, some of them positive, some negative, some perhaps zero. How many points can a graph have if
only a few of its eigenvalues are not positive? The paper in this repository, [paper.tex](paper.tex), gives new upper bounds. The
general one is the first that we know that does not grow exponentially.

The paper is on Hexagon: [hexagon:2612.07602](https://hexagonmath.org/2612.07602).

## The question

Take some points and connect some pairs of them by lines. This is a graph. Write down a square table with a 1 for every connected
pair and a 0 for every other pair. This table is the adjacency matrix of the graph. It has as many eigenvalues as the graph has
points, and their sum is always 0.

An example: five points in a circle, each connected with its two neighbors. The eigenvalues are

    2     0.618     0.618     -1.618     -1.618

Three are positive and two are not. Let f(q) be the largest number of points of a graph with at most q eigenvalues that are not
positive. The example shows that f(2) is at least 5. The values f(1), f(2), f(3), f(4) are 2, 5, 9, 15 [1].

B. Mohar asked whether f(q) grows like the square of q. In September 2026 C. Elphick, H. Kumar, S. Pragada and T. Jung Spier showed
that it can be larger, about the power 7/3 of q for infinitely many q [2]. In the other direction only bounds were known that grow
exponentially. Whether there is a bound like q^10 or any other fixed power is an open problem [2, 3].

## The results

1. There is a constant C such that f(q) <= 2^(C sqrt(q) log q) for all q >= 2. So a graph with q negative eigenvalues has at most
   2^(C sqrt(q) log q) positive ones. The question about a fixed power stays open.

2. Take a graph with q negative eigenvalues and leave out its largest eigenvalue. For the other positive eigenvalues

       (their sum)^2  <=  (q+1)(q+2)/2  *  (the sum of their squares).

   In the example q is 2, the left side is 1.236^2 = 1.53, and the right side is 6 * 0.764 = 4.58. In words: if there are many
   positive eigenvalues, they cannot all be of similar size. The factor (q+1)(q+2)/2 is nearly the best possible one for large q.

3. Bounds for small cases. NPO(k) is the smallest n such that every graph with n or more points has at least k eigenvalues that are not
   positive, so NPO(k) = f(k-1) + 1.

| k | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | --- | --- | --- | --- | --- | --- |
| lower bound [1] | 22 | 29 | 37 | 46 | 56 | 67 |
| new upper bound, from f(4) = 15 | 34 | 64 | 115 | 209 | 385 | 763 |
| new upper bound, from f(5) = 21 | 22 | 50 | 99 | 186 | 354 | 711 |
| bound from Ramsey numbers [4, 5] | 202 | 702 | 2504 | 8675 | 30695 | 117552 |

The value f(5) = 21 is from a companion paper, "Every graph on 22 vertices has at least six nonpositive eigenvalues", which uses a
computer search. The rest does not depend on it.

## Other work of December 2026

- L. Eriksson gave graphs that show that f(q) is at least about the power 5/2 of q for infinitely many q (9 December) [8], more than
  the 7/3 above.
- After the first version of this paper J. J. Gebendorfer announced the bound f(q) <= 2^(12 sqrt(q)), without the logarithm (29
  December) [9]. This would answer question (2) of the paper.
- After the first version of this paper S. Lee reported better bounds for small cases, among them NPO(7) = 29 and NPO(8) <= 46 with a
  computer (29 December) [10]. The first of these would answer question (4) of the paper.

These proofs were not checked here.

## The idea of the proofs

The table of 0 and 1 is a difference of two parts, one for the positive and one for the negative eigenvalues. If there are only q
negative eigenvalues, both parts are small on average. S. Lovett [6] and T. Rothvoss [7] showed for a related problem that such a table
has two large groups of rows and columns between which nearly all entries are equal. The negative eigenvalues are then divided between
the two groups, so one group has only about half of them. This is repeated until almost none are left.

For the inequality one takes the negative part X of the table, together with the largest eigenvalue, and looks at the table with the
entries x^2 + x. These are small where an entry x is close to 0 or to -1, and the new table has at most (q+1)(q+2)/2 positive
eigenvalues.

## Check it

The two programs need Python 3.8 or later and no other packages, and each runs for a few seconds. The last line of each has to be
CONFIRMED.

    python3 verify.py
    python3 second_check.py

The first one proves every line of the table in the paper by a comparison of two whole numbers, so nothing is rounded. Then it tests the
inequality and the steps of the proofs on small graphs. The second one shares no code with it and uses other methods. The first result
cannot be tested in this way, because it says nothing about graphs of a size that a computer can handle. It rests on its proof.

## Earlier work

- The question, the values up to f(4), the lower bounds and an upper bound with Ramsey numbers are from Charles, Farber, Johnson and
  Kennedy-Shaffer [1]. An equivalent function was studied before by Akbari, Cameron and Khosrovshahi.
- The method for the first result is from the work on the log-rank problem [6, 7]. The halving is similar to an argument of Nisan and
  Wigderson for the rank of a table.
- The inequality is related to the absolute bound for strongly regular graphs of Delsarte, Goethals and Seidel. Akbari, Elphick, Kumar,
  Pragada and Tang [3] conjectured that this bound holds for all graphs. It does not [2].

How the work was made is stated in the Acknowledgments of the paper.

1. Z. B. Charles, M. Farber, C. R. Johnson and L. Kennedy-Shaffer, [Nonpositive eigenvalues of the adjacency matrix and lower bounds
   for Laplacian eigenvalues](https://arxiv.org/abs/1108.4810), *Discrete Mathematics* 313 (2013), 1441-1451.
2. C. Elphick, H. Kumar, S. Pragada and T. Jung Spier, [Resolution of a problem of Mohar on non-positive
   inertia](https://arxiv.org/abs/2609.06319), preprint, September 2026.
3. S. Akbari, C. Elphick, H. Kumar, S. Pragada and Q. Tang, [A new conjecture on the inertia of
   graphs](https://arxiv.org/abs/2508.01163), *Discrete Mathematics* 349 (2026), 114953.
4. J. Acevedo, G. Blekherman, S. Debus, S. Lee and C. Riener, [Eigenvalues of locally positive semidefinite matrices: Frames,
   Grassmannians, Graphs, and the GTZ Conjecture](https://arxiv.org/abs/2612.26932), preprint, December 2026.
5. S. P. Radziszowski, [Small Ramsey numbers](https://www.combinatorics.org/ojs/index.php/eljc/article/view/DS1), *Electronic Journal of
   Combinatorics*, Dynamic Survey DS1, revision 18, April 2026.
6. S. Lovett, [Communication is bounded by root of rank](https://arxiv.org/abs/1306.1877), *Journal of the ACM* 63 (2016), no. 1, Art. 1.
7. T. Rothvoss, [A direct proof for Lovett's bound on the communication complexity of low rank
   matrices](https://arxiv.org/abs/1409.6366), preprint, 2014.
8. L. Eriksson, [Surpassing the 7/3 exponent in Mohar's non-positive inertia
   problem](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX), working paper, 9 December 2026.
9. J. J. Gebendorfer, [Weighted independent sets in graphs with few negative
   eigenvalues](https://doi.org/10.5281/zenodo.25733803), preprint, 29 December 2026.
10. S. Lee, [Nonpositive eigenvalues of graphs](https://github.com/TheNitromeFan/npo), notes and programs, 29 December 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
