# The Turán number of the hexagon and optimality of partial duplication

Peiwei Wu ([ORCID](https://orcid.org/0009-0008-3096-1669)) and Qian Peng ([ORCID](https://orcid.org/0009-0009-2486-2485))  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact verifier](verify.py)

## Results

For ordinary six-cycles, including those with chords, the paper proves
`ex(n,C₆) ≤ C_* n^(4/3) + O(n)` with a uniform linear remainder and

```text
0.58654261586127220712 < C_* < 0.58654261586127220713.
```

Relative to [Das, Islam, Mohapatra and Sen, Theorem 1.1](https://arxiv.org/abs/2609.10003), the coefficient decreases by about 0.027772. This closes 34.52% of the gap to the [Füredi–Naor–Verstraëte subsequence lower bound](https://doi.org/10.1016/j.aim.2005.04.011). The decrease relative to the [December 27 bound of 0.59](https://github.com/adamthuvesen/unknowns/blob/main/bounds/degree/degree.pdf) is about 0.003457.

Theorem 2 proves the exact asymptotic optimality of partial duplication for six-cycle-free graphs mapping vertex-surjectively to an N-vertex base with no triangles, squares or six-cycles and degrees uniformly asymptotic to N^(1/3). It covers orders N ≤ n ≤ 9N, and also bounded n/N if the sum of the squared fiber sizes is o(N^(4/3)). The sharp coefficient is `L_* = 3(√5 − 2)/(√5 − 1)^(4/3)`. It is attained along every admissible base sequence at n/N tending to √5 − 1.

The local comparison is tight with its other parameters fixed. The maximum over total label masses is exact. Joint attainment, global optimality over endpoint weights, convergence of the unrestricted normalized extremal number and the value of its limsup remain open.

## Reproduction

Run these commands in the directory containing this file. Check the distributed files before rebuilding, since PDF metadata can change on recompilation.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
```

The verifier requires **Python >= 3.9** and uses only the standard library. Keep assertions enabled. Do not use `-O`, `-OO` or set `PYTHONOPTIMIZE`. No solver, external data file or network connection is needed for the verification. Tectonic builds the paper from the single source file with its bibliography and coefficient tables included.

## Verification scope

- `constants` and `aggregate` check the label weights, the equality state, matrix signs and the algebraic enclosure of the leading coefficient.
- `continuum` checks the polynomial controls on 360 initial products of tetrahedra. It resolves 171,509 leaves at maximum depth 38 with 18 exact initial equality controls. The final success line reads `PASS all polynomial boxes and tetrahedron pairs resolved`.
- `lifts` checks numerical inequalities and the small fiber cases. `block_checks` includes the four-type example in Section 7. The script also tests an auxiliary scalar comparison, a dual bound, a three-type obstruction, eight midpoint subdivisions and five graph examples.
- The domain cover, combinatorial inequalities, degree reduction, mixing, limiting arguments and construction are mathematical proofs in the paper. The finite graph examples are diagnostics only.

The checksums cover the six other files in this directory. Citation metadata for the software is in [CITATION.cff](CITATION.cff).

## Lean 4 companion archive (partial formalization)

Version `1.0.1` adds the Stage-1 Lean 4 companion archive `ex-c6-lean4-v101.tar.gz`, verified across four independent kernel gates without custom axioms (29 audited root declarations: 26 unconditional core lemmas/enclosures and 3 conditional on the explicit hypothesis `Hexagon.Score.Comparison`; see `SCOPE.md` inside the archive). The finite Python arithmetic certificate (`verify.py`) remains outside the Lean kernel.
