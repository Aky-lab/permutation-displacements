# An Exact Criterion for Permutation Displacements with Frequent Extremes

[Read the paper](paper.pdf) · [Immutable release](https://github.com/Aky-lab/permutation-displacements/releases/tag/v1.0) · [Publication catalogue](https://aky-lab.github.io/publications/)

We characterize the displacement multisets of permutations of a finite interval when both extreme displacements occur sufficiently often. For extremes $-q$ and $v$ and width $Q=q+v$, the test uses the first moment and a family of paths on just $Q$ residues. The paths need at most $qv$ steps in total. If every present interior displacement occurs at least $qv$ times, the path condition reduces to one divisibility test. The total step bound is attained for every even width at least six. A constructive proof separates the bounded routing problem from an arbitrarily large collection of interval rotations.

## Verification

The bound on steps given rising routes and sorted endpoint bounds, including invariance under reordering. Python exercises both the routing test and the construction.

Lean checks individual lemmas only. The main results have written proofs. Run from this directory using Tectonic and Lean 4.36.0 via elan. Use Python 3.12 with assertions enabled for the scripts. In the source archive these scripts are under anc/.

~~~sh
tectonic main.tex
lean Checks.lean
python -B check_residue_paths.py
~~~

See [check.log](check.log) for the recorded output.

## Credit and license

[Akram Younso](https://orcid.org/0009-0006-1344-0197) directed the project and is the contact. AI systems developed the mathematical arguments, prepared the text and assisted with verification. The manuscript and TeX source are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Research support

I welcome support from AI research laboratories, particularly computing time and access to advanced AI models for further research and formal verification. [Contact Akram Younso](mailto:AkramYounso@protonmail.com).
