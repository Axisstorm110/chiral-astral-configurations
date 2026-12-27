# Nonexistence of chiral astral k-configurations for odd k ≥ 5

Preprint and supporting code for:

**Syed Hamzah Rizvi.** *Tangents at roots of unity and the nonexistence of chiral astral k-configurations for every odd k ≥ 5, settling the cyclic case of Grünbaum's conjecture on astral 5-configurations.* Preprint, 2026.

[Read the paper (PDF)](paper/chiral_astral.pdf)

## Summary

A geometric (n_k) configuration is a set of n points and n lines in the Euclidean plane such that every point lies on exactly k of the lines and every line contains exactly k of the points. A configuration is astral if its symmetry group has the smallest possible number, ⌊(k+1)/2⌋, of orbits on the points and on the lines, and chiral if that group contains no reflection.

Grünbaum conjectured that there are no astral 5-configurations (*Configurations of Points and Lines*, AMS, 2009, Conjecture 4.1.1). Berman and Bokowski (2008) handled configurations with dihedral symmetry up to explicit bounds, and Berman and Ng (2010) described the chiral case as still unsettled.

This paper proves that no geometric (n_k) configuration with odd k ≥ 5 admits a group of rotations with only (k+1)/2 orbits on the points and on the lines. In particular, there are no chiral astral k-configurations for any odd k ≥ 5, and any astral 5-configuration must have dihedral symmetry and at least 121 points.

## Repository contents

| Path | Contents |
|---|---|
| `paper/chiral_astral.pdf` | The preprint |
| `paper/chiral_astral.tex` | LaTeX source |
| `paper/figures/tangents.pdf` | Figure 1 |
| `code/chiral_astral_search.py` | Script that reproduces every computation in Section 5 |

## Reproducing the computations

The script needs only Python 3 and NumPy.

```
pip install numpy
cd code
python3 chiral_astral_search.py lemma   --mmax 300          # Lemma 10 on all 9,022,397 cases
python3 chiral_astral_search.py search  --mmin 7 --mmax 54  # exhaustive search for k = 5
python3 chiral_astral_search.py steps   --mmin 7 --mmax 30  # every proof step on each candidate
python3 chiral_astral_search.py control --mmin 5 --mmax 30  # k = 4 control
```

## Building the paper

```
cd paper
pdflatex chiral_astral.tex
pdflatex chiral_astral.tex
```

## Status

This is a preprint and has not yet been peer reviewed.

## Disclosure

An AI system (Claude, by Anthropic) assisted in finding the argument and in carrying out the computations, as stated in the paper's acknowledgments. The author has checked the work and takes full responsibility for its content.

## Citation

See [`CITATION.cff`](CITATION.cff), or use the "Cite this repository" button on GitHub.

## License

The paper (`paper/`) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code (`code/`) is licensed under the MIT License. See [`LICENSE`](LICENSE).
