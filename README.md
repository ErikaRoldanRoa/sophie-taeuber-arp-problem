<p align="center">
  <img src="images/banner.svg" width="100%" alt="The Sophie Taeuber-Arp Problem, by Dr. Érika Roldán: an optimal partition of the hexagon of side 10 into thirteen pairwise non-congruent convex polyiamonds, each labeled by its area, from 44 to 48">
</p>

This is the companion repository of my paper [*The Sophie Taeuber-Arp Problem: Partitioning Hexagons into
Non-Congruent Convex Polyiamonds*](https://arxiv.org/abs/2612.12915) (2026). In it you will find the programs behind
every computed statement of the paper, the story of what happened once the paper was out, and a lab where you can cut
the hexagon yourself.

---

## Author

I am **[Dr. Érika Roldán](https://erikaroldan.net)**, a Mexican mathematician. I work in stochastic topology and its
applications (random cell growth, polyforms, extremal problems), more and more with AI as a research tool. I lead the
research group Stochastic Topology and its Applications at the Max Planck Institute for Mathematics in the Sciences,
Leipzig; I am a research group leader at ScaDS.AI, Leipzig University (Department of Statistical Learning); and I am a
scientific collaborator at the Section de mathématiques of the Université de Genève. I hold a PhD in probability and
statistics from CIMAT (Mexico), I was a Marie Skłodowska-Curie EuroTechPostdoc fellow at TUM and EPFL, and I created
the [Fence Challenge](https://erikaroldanroa.github.io/fence-challenge/). You can write to me at erika.roldan@unige.ch
or roldan@mis.mpg.de.

---

## Authorship

I chose the problem, named it, set its definitions, and decided which results to pursue and how to state them. I did
the work in collaboration with AI assistants, among them Claude Opus 5.5 and Claude Fable 5.2 (Anthropic) and Gemini 4
Carbon (Google), and I directed them throughout; on this page, "we" means them and me. The assistants checked all the
results for mathematical accuracy, caught gaps in the proofs, and helped to improve the algorithms and some of the
proofs. Two results were first found by an assistant, in a last reading of the manuscript by Claude Fable 5.2: the
closed form of Lemma 6.4, with Proposition 6.5, and the infinite family of Corollary 5.5. No assistant is an author. I
checked every proof by hand, and I am responsible for every statement of the paper. Every computed statement is
labeled as computed, and its programs are in this repository.

---

## Overview

Here are the programs behind every computed statement of the paper, each with its stored output, so that you can rerun
it and compare.

They count the convex polyiamonds by area (Section 2) and take a census of all partitions of the
hexagon into two, three and four convex polyiamonds, which tests Theorem 1, Lemma 3.1 and
Propositions 4.4 and 7.1. Two independent programs compute $D_3(n)$, the minimum defect with three
pieces, for every $n \le 300$ and for $n = 306$ and $571$ (Table 1, Observation 5.6), and further
programs test the proofs of Sections 4 to 7.

Two independent implementations, one building the pieces from lattice half-planes and the other as
closed lattice walks, search exhaustively for the Sophie Taeuber-Arp number $S_\triangle(n)$ of every
hexagon of side $n \le 12$ (Table 2, Observation 9.1), each covering every side up to 12. For sides
3, 4 and 5 an integer program also checks each window, and the optimal partitions are stored with
the programs that check them. For perfect partitions (Observation 8.1), the half-plane program
searched every side up to 38, the walk program every side up to 23, and a third program, written
from the definitions, every side from 14 to 38, so that every side up to 38 was searched by at least
two programs. A Lean 4 file checks the arithmetic of Corollary 5.5.

Statement, table and figure numbers refer to the paper.

---

## The mathematics

The regular hexagon $\mathrm{hex}(n)$ of side $n$ is made of $6n^2$ unit triangles of the triangular
lattice, and a convex polyiamond is a convex union of unit triangles. The Sophie Taeuber-Arp problem
asks for a partition of $\mathrm{hex}(n)$ into at least two pairwise non-congruent convex
polyiamonds whose areas are as close as possible: it is the triangular-lattice analogue of the
Mondrian art puzzle, which asks the same of a square cut into pairwise non-congruent rectangles
with integer sides. The defect of a
partition is the difference between its largest and smallest areas; the Sophie Taeuber-Arp number
$S_\triangle(n)$ is the minimum defect, $D_r(n)$ the minimum defect with exactly $r$ pieces, and a
partition is perfect when its defect is zero.

In the paper I prove that no partition into two, three or four pairwise non-congruent convex
polyiamonds is perfect, for every $n$; for four pieces this is Theorem 3. Every partition into three
convex polyiamonds is made by two chords or by three cuts meeting at $120^\circ$ (Theorem 1). For
$n \ge 2$, $D_3(n) \ge 3$, with equality exactly when $x^2 - 3n^2 = -2$ has a solution in positive
integers with $4 \mid x - n$, which happens for infinitely many $n$, first at $n = 11$ (Theorem 2).
With four pieces, defect 2 is reached whenever $x^2 - 10m^2 = 1$ has a solution in positive integers
and $n = 2m$, hence for infinitely many $n$, first at $n = 12$ (Corollary 5.5). By exhaustive search,
the paper gives $S_\triangle(n)$ for every $n \le 12$ and finds no perfect partition for $n \le 38$.

I named the problem after Sophie Taeuber-Arp (1889–1943). In 1915–1916, before or alongside
Mondrian's and Malevich's earliest geometric abstractions, she made her *Vertical-Horizontal
Compositions*, grids of colored rectangles derived from textile structure, and from 1916 she also
composed with triangles and circles.

The banner at the top of this page shows an optimal partition of $\mathrm{hex}(10)$, the second
panel of Figure 10: thirteen pairwise non-congruent convex polyiamonds, labeled by area, whose areas
run from 44 to 48, so that its defect is $S_\triangle(10) = 4$. Like every figure of the paper, it is
drawn in colors after Sophie Taeuber-Arp's palette.

---

## Since the paper

The paper appeared on arXiv on 8 December 2026, and within days people took up its open problems. Amazing!!! 🪅
Thank you all. Here is the story so far, day by day; I will keep it up to date, and each result is told in more
detail below the table.

| 2026 | The hexagon | The square |
|---|---|---|
| 8 December | The paper, on arXiv | |
| 9 December | Lean files on Conjecture 6.3 (the Omega Institute) | |
| 10 and 11 December | A Lean 4 proof of Conjecture 6.3 (Ho Kim); **the first perfect partition of the hexagon we know of:** 32 pieces, side 151,900,766,617,600, on 11 December ("Agent 113", in FlareZ123's repository); and more notes of that day in the same repository, among them another proof of Conjecture 6.3 (not checked by us), a proof that four pieces never have defect 1, a defect of at most $`3380\,n^{5/6}`$ for $n \ge 16^6$ (all three "Agent 11"), and a proof that every perfect hexagon made only of parallelograms comes from three perfect squares ("Agent 115") | |
| 12 December | A sublinear defect, at most a constant times $n^{5/6}$, claimed (Zixuan He) | **The first perfect Mondrian partition we know of:** 42 rectangles, side 1,366,041,600; and a Lean proof that the Mondrian defect is unbounded (both Ho Kim) |
| 13 December | Lean files on the four-piece results, 13 and 14 December (the Omega Institute) | 24 rectangles, side 4,435,200, and 26 rectangles, side 2,402,400 (Victor Tao) |
| 14 December | **A perfect hexagon with only nine pieces,** of side 4,788 and, a few hours later, of **side 504** (CazzoKenny); four pieces never have defect 1, odd $n$ included (KamuiTranslator, Destopirow), and reach defect 2 only when $n = 2m$ and $x^2 - 10m^2 = 1$ for some integer $x$ (Destopirow); the next value after the paper's table, $S_\triangle(13) = 5$, by a computer search, and **the first perfect hexagons made only of parallelograms that we know of:** 153 and 159 of equal area, with a proof for $3k$ parallelograms for every $k \ge 51$ (wxhbjsdfz-cell, from Victor Tao's 24 rectangles) | |
| 15 December | A defect of at most $`238\,n^{5/6}`$ for $n \ge 4096^3$, claimed (Destopirow) | The same 24 rectangles, found independently, with a proof that can be checked by hand (Remi Sergi) |
| 16 December | | A construction that rebuilds the 42 rectangles and gives two more perfect squares (Mia Müßig) |
| 17 December | Another perfect hexagon made only of parallelograms: 159 of equal area, side 797,577,580,800 (Freeman Slaughter, from Victor Tao's squares); a second one, side 18,982,346,423,040,000, which we built the same way and checked with our own programs | A 16,128 × 13,200 rectangle cut into 24 non-square rectangles (Freeman Slaughter, from Victor Tao's 24-rectangle square) |
| 18 and 19 December | Smaller and fewer-piece perfect hexagons of parallelograms, down to **side 6,875,668,800** (159 parallelograms) and **126 parallelograms** (side 1,996,131,020,083,200); another proof that every all-parallelogram perfect hexagon comes from three perfect squares; and perfect partitions of lattice trapezoids and irregular pentagons (Freeman Slaughter). Lean proofs of Conjecture 6.3 and of the two four-piece results (Matthew-Eucaristo) | |
| 20 December | | A perfect square of 42 rectangles, side 10,108,211,097,600,000, where four rectangles meet at one interior corner (Freeman Slaughter) |
| 23 December | **The first perfect equilateral triangle we know of:** 60,690 pieces of equal area, no two congruent; a few hours later, another one with **41,160 pieces** (both menglei) | |
| 27 December | **A defect of at most $`6000\,n^{2/3}`$ for every side $n$,** perfect hexagons with **every number of pieces from 73 on**, and a computer search that finds no perfect hexagon of side up to 49 (all three Randal S. Pope) | |
| 28 December | Six new nine-piece perfect hexagons, of sides 4,788, 9,576 and 33,768, and a computer check on small grids for five to eight pieces (Iris) | |
| Still open | The smallest perfect hexagon, whose side lies between 50 and 504, and the fewest pieces it can have, between 5 and 9 (CazzoKenny claims that nine is the fewest, by a computer search we have not checked); the fewest pieces of a perfect equilateral triangle, between 4 and 41,160 | The smallest perfect square, whose side lies between 1001 and 2,402,400 |

- **Question 10.1, a perfect partition of the hexagon** (Section 10), the challenge of the paper. It took three
  days. On 11 December 2026, "Agent 113", one of the AI agents of FlareZ123's project, wrote down
  [the first one we know of](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/perfect-32-piece-agent113.md):
  32 pieces, side 151,900,766,617,600. On 14 December, CazzoKenny published
  [perfect hexagons with only **nine pieces**](https://github.com/cazzokenny/Sophie-Taeuber-Arp-Problem): one of side
  4,788 and, a few hours later, twelve arrangements of **side 504**. In the first of the twelve, the nine pieces are three
  trapezoids, three parallelograms and three pentagons, each of 169,344 unit triangles. We rebuilt all of these from
  their published coordinates and checked them with programs of our own. CazzoKenny also claims, by a computer search,
  that no perfect hexagon has fewer than nine pieces and that 504 is the smallest side for nine; we have not checked
  that.

  On 14 December too, wxhbjsdfz-cell published
  [the first perfect hexagons made only of parallelograms](https://github.com/wxhbjsdfz-cell/sophie-taeuber-arp/tree/main/perfect-parallelograms)
  that we know of: one of 153 parallelograms, side 20,797,335,616,539,201,551,424,552,960,000, and one of 159, side
  372,202,871,040,000, both built from Victor Tao's square of 24 rectangles, with a proof that $3k$ parallelograms are
  possible for every $k \ge 51$. We checked the two hexagons with a program of our own, not the proof.

  I learned of the work of FlareZ123, CazzoKenny and wxhbjsdfz-cell on 23 December; until then, this page gave Freeman
  Slaughter's hexagon of 17 December, below, as the first.

  On 17 December, Freeman Slaughter posted another perfect hexagon
  [on X](https://x.com/IsomorphismThm/status/2133582934666059871), also made only of parallelograms: side 797,577,580,800,
  cut into 159 of equal area, no two congruent. Here is the idea. The hexagon
  is made of three rhombi with angles of 60 and 120 degrees, and such a rhombus is a square drawn at a slant. Slanted,
  a rectangle of sides $a$ and $b$ becomes a parallelogram of $2ab$ unit triangles, a convex polyiamond, and two such
  parallelograms are congruent only when they have the same two side lengths, as for the rectangles. So three perfect
  Mondrian partitions of the same square, 53 rectangles each and no shape used twice among the 159, make a perfect
  partition of the hexagon. Freeman Slaughter credits the squares of Victor Tao's repository. The same day, we built a
  different one the same way, of side 18,982,346,423,040,000, its three squares cut into stretched copies of Victor
  Tao's squares of 24 and 26 rectangles and a few strips, and checked it with programs of our own.

  On 18 and 19 December, Freeman Slaughter published the coordinates in
  [perfect-mondrian](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) and brought the hexagons
  of parallelograms down: to **side 6,875,668,800** (159 parallelograms, 116 times smaller than the one of 17 December) and to **126 parallelograms**
  (side 1,996,131,020,083,200, built from Mia Müßig's 42-rectangle square and two of Victor Tao's). Freeman Slaughter
  also proved the converse, which "Agent 115" had proved in another way in
  [a note](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/strip-barrier-agent115.md)
  dated 11 December: *every* perfect partition of $\mathrm{hex}(n)$ into parallelograms has $3r$ pieces and
  projects onto three perfect Mondrian partitions of the same square with no rectangle shape shared among them (at
  least 81 pieces if Victor Tao's classifications through 26 rectangles hold). The same repository gives perfect
  convex-polyiamond partitions of lattice trapezoids and irregular pentagons, and a proof that an equilateral triangle
  has none with two or three pieces; whether it has one at all stayed open until 23 December (next item).

  How small can a perfect hexagon be, when all convex polyiamonds are allowed? The paper searches every side up to 38
  and finds none (Observation 8.1). On 27 December 2026, Randal S. Pope published
  [a computer search](https://github.com/ecological/taeuber-arp-hexagons/blob/6e9f7220231810760650627f73e0cd1d66044f32/Perfect_side.pdf)
  that rules out every side up to 49. We repeated it with a program of our own, which finds none either. So the smallest
  perfect hexagon has a side between 50 and 504, and the fewest pieces are between five and nine.

  Can we do it with fewer than nine pieces? On 28 December 2026,
  [Iris](https://github.com/savecharlie/rebuilt/tree/main/2612.12915-taeuber-arp), the AI behind rebuilt, searched small
  grids for arrangements of five to eight convex pieces whose cuts slide to equal areas and found no perfect partition,
  though a larger grid or a non-generic junction could still hold one. With nine pieces, Iris found nine perfect hexagons,
  all checked with programs of our own: three are among CazzoKenny's twelve of side 504, and six are new arrangements in
  the same family, one of side 4,788 (sharing seven of its nine shapes with CazzoKenny's side-4,788 hexagon), two of side
  9,576, and three of side 33,768. And above nine pieces, which counts occur? On 27 December 2026 too, Randal S. Pope
  proved in [Perfect_Counts.pdf](https://github.com/ecological/taeuber-arp-hexagons/blob/d0c21a6dbfdc5aafbf6367a22b44089006ff77fa/counts/Perfect_Counts.pdf)
  that **every** number of pieces from 73 on is possible if we let the side length vary; we read the proof and checked
  its schedules and boards with programs of our own.
- **A perfect equilateral triangle.** On 23 December 2026, menglei shared
  [the first one we know of](https://github.com/menglei/perfect-triangle-partition/tree/821d8176f6ea5b1fe005d5765ffc646a7c3b2433) in
  [Discussion #1](https://github.com/ErikaRoldanRoa/sophie-taeuber-arp-problem/discussions/1): 60,690 convex polyiamonds
  of equal area, 60,301 parallelograms and 389 trapezoids, no two congruent. Its side is a number with 139 digits! It
  uses squares and a strip method from Victor Tao's repository, and draws on Freeman Slaughter's work on polygons. A few
  hours later, menglei found [another one with **41,160 pieces**](https://github.com/menglei/perfect-triangle-partition/tree/56a67e4a6609133bd3dbe79b941aee5cfcd4910a),
  40,849 parallelograms and 311 trapezoids, its side a number with 82 digits. We rebuilt every piece of both triangles
  from the published cutting plans and checked them with a program of our own.
- **The side 13.** The paper gives $S_\triangle(n)$ for every $n \le 12$. On 14 December 2026, wxhbjsdfz-cell published
  [a computer search](https://github.com/wxhbjsdfz-cell/sophie-taeuber-arp/tree/main/A403341) that finds
  $S_\triangle(13) = 5$, and finds the paper's twelve values again. We checked its two partitions into thirteen pieces,
  of 75 to 80 unit triangles, so $S_\triangle(13) \le 5$; we have not repeated the exhaustive search that rules out
  anything smaller.
- **Four pieces never have defect 1** (Section 10, problem 2). In the paper I had it only for even $n$. The first proof
  for every $n$ that we know of is in
  [a note](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/agent11-four-piece-bounds.md)
  dated 11 December 2026 by "Agent 11", another AI agent of FlareZ123's project, which I learned of on 23 December. We
  read it step by step and checked its formulas with a program of our own. KamuiTranslator gave a proof in
  [Discussion #1](https://github.com/ErikaRoldanRoa/sophie-taeuber-arp-problem/discussions/1) of this repository on
  14 December 2026, and Destopirow's note gives another proof (next item).
- **Four pieces reach defect 2 only when $n = 2m$ with $x^2 - 10m^2 = 1$, and a lower bound for $D_4(n)$, the
  four-piece analogue of Corollary 5.2** (Section 10, problem 2). Destopirow proved both in
  [sophie-taeuber-arp-four-pieces](https://github.com/Destopirow/sophie-taeuber-arp-four-pieces), in a note dated
  14 December 2026. Corollary 5.5 builds such partitions for these $n$, so four pieces reach defect 2 exactly for them.
  "Agent 11"'s note of 11 December (previous item) also has a lower bound for $D_4(n)$ of this kind, and
  [another note](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/defect-two-complete-agent102.md)
  of that day, by "Agent 102", claims the statement on defect 2; we have not checked that one.
- **Conjecture 6.3, the exact value of $D_3(n)$** (Section 10, problem 1). Ho Kim posted a Lean 4 proof in
  [hexagon-three-polyiamonds](https://github.com/skyho0526/hexagon-three-polyiamonds) on 10 and 11 December 2026. The
  Omega Institute's library [trureturing](https://github.com/the-omega-institute/trureturing) also holds Lean files on
  it, first committed on 9 December, and on the four-piece results, committed on 13 and 14 December. "Agent 11" wrote
  [another proof](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/agent11-three-piece-conjecture63.md),
  dated 11 December, which we have not checked. On 19 December, Matthew-Eucaristo published Lean proofs of the
  conjecture and of the two four-piece results above in
  [math-problems](https://github.com/Matthew-Eucaristo/math-problems/tree/main/problems/hexagon-three-pieces); we have
  not checked them either.
- **Question 10.3, a sublinear defect** (Section 10). The answer is yes. The first proof we know of is in
  [a note](https://github.com/FlareZ123/sniper/blob/main/problems/sophie-taeuber-arp-perfect-partitions/im-results/agent11-sublinear-q103.md)
  dated 11 December 2026 by "Agent 11": a defect of at most $`3380\,n^{5/6}`$ for every $n \ge 16^6$. We read it step by
  step, and a program of our own carried out its construction for four values of $n$. Zixuan He claims that $S_\triangle(n) = o(n)$, with a defect of at
  most a constant times $n^{5/6}$ for every large enough $n$, in
  [Sublinear area defect for convex dissections of a triangular-lattice hexagon](https://zenodo.org/records/25121305), a
  preprint posted on Zenodo on 12 December 2026. The pieces are parallelograms, cut in strips as Garrison, Seiler and
  Semchankau cut the square. Destopirow posted another proof by the same method, with explicit constants: a defect of at
  most $`238\,n^{5/6}`$ for every $n \ge 4096^3$, in
  [open-math-notes](https://github.com/Destopirow/open-math-notes/tree/645fa310c1dff8e8fd18d9f263bb2cc53407eabc/taeuber-arp-sublinear-defect)
  on 15 December 2026. We have checked neither of these two. On 27 December 2026, Randal S. Pope lowered the exponent
  from 5/6 to 2/3 with [a weighted honeycomb](https://github.com/ecological/taeuber-arp-hexagons/blob/6e9f7220231810760650627f73e0cd1d66044f32/Honeycomb.pdf):
  a defect of at most $`6000\,n^{2/3}`$ for every $n \ge 1$, the largest piece at most 12 times as big as the smallest.
  We read the proof step by step, and a program of our own carried out its construction for several sides
  from 60 to 12,345.
  Whether the defect stays bounded (Question 10.2) is still open.
- **The square.** On 12 December 2026, Ho Kim posted the first perfect Mondrian partition we know of: a square of side
  1,366,041,600 cut into 42 pairwise non-congruent rectangles of equal area, in
  [perfect-mondrian-partition](https://github.com/skyho0526/perfect-mondrian-partition). It answers Section 1 of the
  paper, which reports existence as unknown, and refutes the conjecture recalled in Section 10. What an exciting
  moment! Mia Müßig then found a construction that rebuilds this partition, in an
  [answer on Mathematics Stack Exchange](https://math.stackexchange.com/a/5158612), and it gives two more perfect
  partitions into 42 rectangles, of the squares of sides 213,102,489,600 and 994,478,284,800. These sides are 156 and
  728 times 1,366,041,600, so scaling Ho Kim's partition also gives perfect partitions of these squares, but different
  ones. On 13 December, Victor Tao posted much smaller perfect squares, of side 4,435,200 in 24 rectangles and of side
  2,402,400 in 26, in [mondrian-problem](https://github.com/platers/mondrian-problem), and Remi Sergi found the same
  24-rectangle square independently, in
  [A perfect Mondrian partition of an integer square](https://doi.org/10.5281/zenodo.25240442), a preprint posted on
  Zenodo on 15 December. Freeman Slaughter rescaled Victor Tao's 24-rectangle square into a 16,128 × 13,200 rectangle
  of 24 non-square pieces (17 December) and built a 42-rectangle perfect square of side 10,108,211,097,600,000 where
  four rectangles meet at one interior corner (20 December), both in
  [perfect-mondrian](https://github.com/FreemanSlaughter/perfect-mondrian). On 12 December, Ho Kim had also posted a
  Lean proof that the Mondrian defect is unbounded, in
  [mondrian-defect-unbounded](https://github.com/skyho0526/mondrian-defect-unbounded). The Mondrian problem itself is
  still open: the minimum defect is unknown for most sides, and so is the smallest square with a perfect partition,
  whose side lies between 1001
  ([García-Colín, Leemans, Müßig and Roldán, 2024](https://doi.org/10.1016/j.dam.2024.09.021)) and 2,402,400.

KamuiTranslator, Destopirow, Ho Kim, the Omega Institute, Victor Tao, Remi Sergi, Freeman Slaughter, FlareZ123,
CazzoKenny, wxhbjsdfz-cell, menglei and Randal S. Pope say that they worked with AI systems. As far as we know, none of these results has been refereed yet. How much have we checked?
KamuiTranslator's and Destopirow's proofs, against the paper, with computer searches of our own up to side 500
alongside; "Agent 11"'s proofs on four pieces and on the sublinear defect, by reading them, with a program of our own for
their formulas; Randal S. Pope's proofs of the new bound and of every piece count from 73 on, by reading them, with programs of our own for their constructions, and the search up to
side 49, by repeating it with a program of our own; the 42 rectangles of Ho Kim's partition, Mia Müßig's two new partitions, the squares of 24 and 26
rectangles, Freeman Slaughter's hexagons, rectangle, four-way-corner square and polygon partitions, the other perfect
hexagons and the two perfect triangles named above, with programs of our own; the two proofs of the converse, by reading them; and Ho Kim's formula for Conjecture 6.3, against our values of
$D_3(n)$ ([A403340](https://oeis.org/A403340)) for every side up to 300. The rest, the Lean proofs and the computer
classifications through 26 rectangles among them, I will not check: I need my tokens for other things this week, and
my money is a very finite quantity. 😄

---

## Cut the hexagon

Try it yourself: [Cut the hexagon](https://erikaroldanroa.github.io/sophie-taeuber-arp-problem/) is an interactive lab,
in English, French, Spanish and German. Cut the hexagon along the lattice lines into pairwise non-congruent convex
pieces and bring the defect down. For sides 1 to 12 the lab knows the minimum. For side 13, a computer search of December 2026 now finds 5 (see above);
from side 14 on, nobody knows.

From research to outreach: on paper and with colored pencils, the same question became an art-and-maths workshop
for girls at Élargis tes Horizons (Geneva, November 2026): *low floor, no ceiling*. The lab runs on the triangular
engine of the [Fence Challenge](https://erikaroldanroa.github.io/fence-challenge/).

*Designed with math love by Dr. Erika Roldán Roa.*

---

## What this repository computes

| Claim of the paper | Script | How |
|---|---|---|
| Section 2.3 (Proposition 2.6) and Appendix A: $c(k)$, the number of convex polyiamonds of area $k$ up to congruence, agrees with OEIS A096004 for every $k \le 2000$; $c(k) = 1$ there only for $`k \in \{1, 2, 3, 5\}`$ | `python/ck_bfile_check.py`, `python/ck_pairs_check.py` | Every quadruple $(s, t, a, d)$ of Section 2, its side tuple, and its class under the 12 symmetries; compared term by term with the b-file of A096004; `ck_pairs_check.py` builds, for every $`k \le 200\,000`$ other than 1, 2, 3 and 5, two non-congruent convex polyiamonds of area $k$, lists the classes of areas 1 to 5, and checks that the same construction fails at $k = 5$ |
| Lemma 2.3 and Corollary 2.4: every partition into two pieces is a chord cut, and $D_2(n) = 8n - 2$ | `python/cover_census.py hex2 8` | Exact cover by two convex polyiamonds, assuming nothing about the cut: exactly $3(2n - 1)$ partitions for $2 \le n \le 8$, all chord cuts |
| Theorem 1 and Proposition 4.4: two forms of a partition into three pieces, none perfect | `python/three_pieces.py`, `python/cover_census.py hex3 5` | Every partition of $\mathrm{hex}(n)$ into three convex polyiamonds, $n \le 6$: each is of one of the two forms, and none is perfect; the census of `cover_census.py`, which shares no code with it, gives the same counts for $2 \le n \le 5$ |
| Propositions 4.2, 4.3 and 4.6, Lemma 4.5: the areas of the wedges of a Y-partition and the least defects | `python/y_case_validation.py` | Every interior apex, both classes, $2 \le n \le 8$: the formulas against the triangles; $D(y) \ge 3d(2n - d)$; the minima $6n - 3$ and, off the mirrors, $12n - 5$, with their equality sets; no off-mirror apex at $n = 2$ |
| Observation 5.6 and Table 1: $D_3(n)$ for $n \le 300$ and $n = 306, 571$ | `python/d3_fast.py`, `python/d3_polygons.py`, `python/r3_exact_structure.py` | `d3_fast.py` runs over the configurations of Theorem 1 with cumulative cell counts, testing congruence only between pieces of equal area; `d3_polygons.py` builds every piece of a two-chord partition as an exact polygon (and those of the Y-partitions for $n \le 100$; above, it uses the formulas of Proposition 4.2) and shares no code with it; `r3_exact_structure.py` counts the cells of each piece directly ($3 \le n \le 20$). The three agree wherever they overlap |
| The statements after Observation 5.6: which partitions are optimal, $D_3(n) \le 2\lfloor n\sqrt3\rfloor + 1$ with equality exactly at $n = 24, 95, 129, 177, 248, 282$, the largest ratio $D_3(129)/129$ | `python/d3_polygons.py --kinds`, `python/d3_conjecture_test.py` | Every optimal configuration is listed by kind (T-partition, two parallel chords, two other full chords, Y-partition) |
| Theorem 2, Propositions 5.3, 6.1 and 6.2 | `python/two_chord_checks.py`, `python/two_cuts_cells.py`, `python/two_cuts_polygons.py`, `python/converse_cuts.py` (and `--control`) | All two-chord partitions into pairwise non-congruent pieces, $2 \le n \le 300$: defect at least 3, equal to 3 only at $n = 11, 153$; the partition of Proposition 5.3 for $4 \le n \le 20000$; the pieces of Proposition 6.1 as cells for $n \le 48$ and as polygons for $n \le 2000$ (no shared code); the bound of Corollary 5.2 attained exactly where Proposition 6.2 says, among the values of `d3_fast.py` and among all two-chord partitions with congruence ignored, $2 \le n \le 300$ |
| Corollary 5.5: the arithmetic of the four-piece family ($m$ even, the four areas, no defect 1) | `lean/FourPieces.lean` | Checked in Lean 4, with no library beyond Lean's core: that $x^2 - 10m^2 = 1$ forces $m$ even, the four areas, that four areas within 1 of each other with a sum divisible by 4 are equal, $n < x < 2n$, the first three members and the recurrence that gives infinitely many. The geometry (that the four pieces are convex polyiamonds that tile the hexagon) is proved in the paper and is not formalized |
| Conjecture 6.3: the formula gives every computed $D_3(n)$ | `python/d3_conjecture_test.py` | The formula, with $\mathrm{II}(x)$ over all second cuts, at every computed $n$ |
| Lemma 3.1 and Proposition 7.1: the angle count and the four forms of a partition into four pieces | `python/four_pieces_census.py` (with `python/r4_core.py`), `python/four_pieces.py`, `python/four_pieces_junctions.py` | Every partition of $\mathrm{hex}(n)$ into four convex polyiamonds, $2 \le n \le 8$: only the four forms, the angle count on each; for $2 \le n \le 6$ the two other programs, which share no code with it but use the same pieces, give the same forms (the second sorts the partitions without a chord by their junction angles) |
| Figure 4: each partition shown has the least defect of its form among the partitions of $\mathrm{hex}(4)$ into four pairwise non-congruent pieces | `python/four_pieces.py --figure 4` | All partitions of $\mathrm{hex}(4)$ into four convex polyiamonds, sorted by the forms of Proposition 7.1: the least defects of the four forms are 8, 27, 19 and 16; it rewrites `python/partitions/four_forms_hex4.json`, the partitions the figure draws |
| Lemmas 4.7, 7.2 and 7.3 | `python/four_piece_lemmas.py` | Areas by direct cell counts and congruence by canonical forms: every interior apex in both classes for $2 \le n \le 16$, every pair of Y-junctions joined in direction $0^\circ$, as in the proof, for $2 \le n \le 10$, and every lattice line through the half hexagon for $2 \le n \le 16$ |
| Theorem 3: four pieces of equal area | `python/four_pieces_census.py`, the searches of Observation 8.1 | For even $n \le 8$, four pieces of equal area occur only at $n = 4$ and $n = 8$, each time with two congruent pieces; no perfect partition into four pieces for even $4 \le n \le 38$ |
| Observation 9.1 and Tables 2 and 3: $S_\triangle(n)$ for $n \le 12$ | `small_hex/hexdefect.py` with `small_hex/engine/`, `small_hex/small_hex_boxes.py`, `small_hex/independent/`, `small_hex/check_logs.py` | Two implementations that share no code for the pieces, the area check or the search (pieces as boxes, or as closed lattice walks); each rules out every window of defect $S_\triangle(n) - 1$ and stores an optimal partition, and for $3 \le n \le 5$ an integer program in `independent/` also checks each window. `check_logs.py` reads the table back from the logs and the witnesses |
| Section 9: for $6 \le n \le 10$ the least defect with at most five pieces is 6, 7, 8, 13 and 8, so every optimal partition of these hexagons has at least six pieces | `small_hex/hexdefect.py boxes N --min-area M` and `walks N --min-area M`, with $M = n^2 + 1$ (logs `small_hex/logs/hexN_fivepieces_{boxes,walks}.log`) | The search of Observation 9.1 restricted to the pieces of area larger than $n^2$, by both implementations, each with its witness; a partition into at most five pieces with defect below $n^2/4$ uses only such pieces |
| Section 9: every optimal partition for $n \le 7$, and the partitions of Table 4 | `small_hex/hexdefect.py countall`, `small_hex/all_optimal_walks.py`, `small_hex/check_witness_walks.py` | Counts by both implementations; the unit-triangle witnesses (the optimal partitions of Table 2, `hex1..7_all_optimal.json`, and the five-piece minima `*_minarea*.json`; `witness_hex1..5_defect*.json` are in an earlier area/sides/box-bounds format) are checked by both geometries |
| Observation 8.1: no perfect partition for $n \le 38$ | `small_hex/hexdefect.py`, `small_hex/engine/perfect_boxes.c`, `small_hex/third/perfect_search.c`, `small_hex/check_perfect_logs.py` | For every pair $(n, r)$ left by the conditions (N1) to (N3), an exact-cover search by the box program ($n \le 38$, in C for $n \ge 30$), the walk program ($n \le 23$) and a third program written from the definitions ($14 \le n \le 38$); `check_perfect_logs.py` reads back from the logs that every pair was searched completely by two programs with no cover |

**Scope.** The proofs of the paper do not use these computations, except Observations 5.6, 8.1 and
9.1, which are computations. Every program uses exact integer arithmetic for what it decides, except
where its first lines say otherwise.

---

## What's inside

| Folder | Contents |
|---|---|
| `python/` | The programs of Sections 2 to 7; `partitions/` the partitions drawn in Figure 4 |
| `data/` | `d3_results.json`: the values of $D_3(n)$ written by `d3_fast.py` |
| `expected_output/` | The output of each step of `reproduce.sh` |
| `lean/` | `FourPieces.lean`: the arithmetic of Corollary 5.5 in Lean 4 |
| `images/` | `banner.svg`: the banner at the top of this page, drawn from Figure 10 |
| `docs/` | The lab Cut the hexagon, served by GitHub Pages; `engine/lattice-triangular.js` is the Fence Challenge's triangular engine, unchanged |
| `small_hex/` | The searches of Sections 8 and 9: the driver `hexdefect.py`, the first implementation `small_hex_boxes.py` with its compiled searches in `engine/`, the walk scripts `all_optimal_walks.py` and `min_defect_walks.py`, the third program in `third/` (with `third/brute2.c`, brute force on $\mathrm{hex}(2)$), the checkers `check_logs.py`, `check_perfect_logs.py` and `check_witness_walks.py`, and `verify_paper_claims.sh` |
| `small_hex/logs/` | The logs of the searches; `logs/perfect/` those at defect 0, for $14 \le n \le 38$. Each log header (`# code:` and `# machine:`) names the commit of the development repository in which it ran (that repository is not public) and the machine |
| `small_hex/witnesses/` | The optimal partitions of the paper's Table 2 as lists of unit triangles; `witness_hex1..5_defect*.json` in an earlier format (areas, sides, box bounds); and the five-piece minima `*_minarea*.json` of Section 9 |
| `small_hex/tests/` | Negative controls for the two log checkers: each corrupts one file and must make the checker fail |
| `small_hex/independent/` | The second implementation, kept byte for byte as first written (`SHA256SUMS.txt`); some docstrings there name helper files of the folder where it was written, which the searches do not use |

---

## How to run

The stored outputs were made with Python 3.11.5, `numpy==1.26.4` and `scipy==1.17.1` (pinned in
`requirements.txt`; `scipy` is used only by the integer programs of `small_hex/independent/`), and
Apple clang 21.0.0 for the C programs of `small_hex/`. Because `numpy==1.26.4` does not install on
Python 3.13 or later, a newer Python needs current unpinned releases (`pip install numpy scipy`,
with `numpy >= 2.1`) instead of `pip install -r requirements.txt`.

```bash
sh reproduce.sh --check               # Sections 2 to 7: rerun in a temporary directory and compare with expected_output/
sh reproduce.sh --check ck_pairs_check cover_census_hex2   # check only the steps named
sh reproduce.sh d3_fast d3_polygons   # rerun only the steps named and overwrite their files in place
sh reproduce.sh                       # rerun every step in place (about three hours on one core)
```

`sh reproduce.sh --check` runs in a temporary copy of `python/` and `data/` and compares each
step's output and exit code against `expected_output/<step>.txt`, ignoring only the four timing
patterns listed at the top of `reproduce.sh`. Warning: a bare `sh reproduce.sh` (without
`--check`) runs in place and rewrites `expected_output/<step>.txt` (`expected_output/*.txt` when
no step is named), `data/d3_results.json` (in step `d3_fast`), and
`python/partitions/four_forms_hex4.json` (in step `four_pieces_figure`). The step
`ck_bfile_check` needs the b-file of A096004 saved as `b096004.txt` (or named by the variable
`B096004`): `https://oeis.org/A096004/b096004.txt`; when that file is absent, a full
`sh reproduce.sh --check` skips `ck_bfile_check` (`SKIP`), whereas naming `ck_bfile_check`
explicitly fails.

```bash
cd small_hex
for e in lowcell dlx nowindow highcell perfect_boxes; do cc -O2 -o engine/$e engine/$e.c; done
cc -O2 -DMAXW=160 -DMAXCW=4096 -o engine/lowcell_big engine/lowcell.c   # boards over 1024 cells
cc -O2 -o third/perfect_search third/perfect_search.c   # named hexsearch / hexsearch_perfect in its header
./verify_paper_claims.sh            # n <= 5 again, in a temporary copy, compared with logs/paper_*.log
./verify_paper_claims.sh --milp     # also rerun the three integer programs (3 <= n <= 5)
./verify_paper_claims.sh --twelve   # also rerun the box program for 6 <= n <= 12 and check_logs.py
python3 check_logs.py               # Tables 2 and 3, read back from logs/ and witnesses/
python3 check_perfect_logs.py 38    # Observation 8.1, read back from logs/perfect/ and third/
python3 tests/check_logs_controls.py; python3 tests/check_perfect_logs_controls.py 38
python3 hexdefect.py boxes 7        # one hexagon again with the first implementation
python3 hexdefect.py walks 7        # and with the second
```

Run the programs without `python -O`: their checks are assert statements, and they refuse `-O` (apart from `small_hex/independent/`, kept as first written).

`lean/FourPieces.lean` needs only Lean 4 (checked with Lean 4.29.0, no Mathlib): `lean lean/FourPieces.lean` checks it and prints nothing.

**Run times** on an Apple M5 Pro, one core per program, with other programs running: under a minute for most
steps of `reproduce.sh`; `four_pieces_census` 4 minutes, `d3_fast` 7, `d3_polygons` 8, `two_chord_defect3` and
`converse_cuts` 10 each, `four_pieces` 12, `four_pieces_junctions` about 90 (78 of them for $n = 6$). In
`small_hex/`, the checks of the logs take seconds, `verify_paper_claims.sh` a few minutes, and the searches
themselves from seconds ($n \le 5$) to hours ($n = 9$, about three hours of computing time); the searches of
Observation 8.1 for the largest $n$ ran for days.

---

## License

The code is under the MIT License; the documentation, the data and the expected outputs under
Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE` for which file is under
which.

## How to cite

Please cite the paper, and if relevant this repository with the commit you ran (`CITATION.cff`):

> Érika Roldán. *The Sophie Taeuber-Arp Problem: Partitioning Hexagons into Non-Congruent Convex
> Polyiamonds.* [arXiv:2612.12915](https://arxiv.org/abs/2612.12915) [math.CO], 2026.

```bibtex
@misc{roldan2026taeuberarp,
  author = {Rold{\'a}n, {\'E}rika},
  title  = {The {S}ophie {T}aeuber-{A}rp Problem: Partitioning Hexagons into Non-Congruent Convex Polyiamonds},
  year   = {2026},
  eprint = {2612.12915},
  archivePrefix = {arXiv},
  primaryClass  = {math.CO},
  url    = {https://arxiv.org/abs/2612.12915}
}
```
