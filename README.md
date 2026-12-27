<div align="center">

# No Chiral Astral Configurations for Odd k ≥ 5

**Settling the cyclic case of Grünbaum's conjecture on astral 5-configurations**

*Syed Hamzah Rizvi · 2026*

[![Paper](https://img.shields.io/badge/paper-PDF-B31B1B?style=flat-square)](paper/chiral_astral.pdf)
[![Status](https://img.shields.io/badge/status-preprint-orange?style=flat-square)](#status)
[![Python](https://img.shields.io/badge/python-3.8%2B-3776AB?style=flat-square&logo=python&logoColor=white)](code/chiral_astral_search.py)
[![Paper license](https://img.shields.io/badge/paper-CC%20BY%204.0-lightgrey?style=flat-square)](LICENSE)
[![Code license](https://img.shields.io/badge/code-MIT-green?style=flat-square)](LICENSE)

<img src="figures/hero.png" alt="Left: an astral (24_4) configuration with 12-fold symmetry. Right: the tangent lemma at the heart of the proof." width="820">

</div>

---

## The result

> **Theorem.** Let *k* ≥ 5 be odd. No geometric (*n*<sub>*k*</sub>) configuration admits a group of rotations with only (*k*+1)/2 orbits on its points and on its lines.

**Corollary.** There are no chiral astral *k*-configurations for any odd *k* ≥ 5. Every astral 5-configuration, if one exists, must have dihedral symmetry and at least 121 points.

## Background

A **geometric (*n*<sub>*k*</sub>) configuration** is a set of *n* points and *n* lines in the plane such that every point lies on exactly *k* of the lines and every line passes through exactly *k* of the points. Highly symmetric configurations are the main source of examples, and the most symmetric ones are called **astral**: their symmetry group has the fewest possible orbits, ⌊(*k*+1)/2⌋, on both points and lines. A configuration is **chiral** if its symmetries are rotations only.

Astral 3- and 4-configurations exist in abundance, as in the left figure above. For *k* = 5, Grünbaum conjectured that none exist (*Configurations of Points and Lines*, AMS, 2009, Conjecture 4.1.1). Berman and Bokowski (2008) ruled out the dihedral case up to explicit bounds and noted that their tools did not reach the chiral case, which Berman and Ng (2010) described as still unsettled. This paper settles it.

## How the proof works

<div align="center">
<img src="figures/proof_overview.png" alt="Four-step proof overview: set up, incidence pattern, key lemma, contradiction." width="900">
</div>

Put the centre of rotation at the origin of the complex plane. A point of one orbit lies on a line of another exactly when a single complex number *z* lies on a tangent of the unit circle at an *m*-th root of unity. The right half of the top figure shows the key observation: when the direction of *z* is a multiple of π/*m*, one such tangency always forces a second one, unless *z* lies on the unit circle. This pins down the size of every *z*, and a rank-one identity among them then gives a contradiction. The whole argument is elementary and fits in a few pages.

## Computational evidence

The theorem was also checked by computer, independently of the proof.

| Check | Range | Outcome |
|---|---|---|
| Exhaustive search for chiral astral 5-configurations | rotation orders 7 ≤ *m* ≤ 54 | **none found** |
| Every proof step on every candidate | 2,927,232 candidates, 7 ≤ *m* ≤ 30 | **no violations** |
| Key lemma (Lemma 10) | 9,022,397 cases, 3 ≤ *m* ≤ 300 | **no violations** |
| Control: same search for *k* = 4 | 5 ≤ *m* ≤ 30 | finds astral 4-configurations at *m* = 12, 18, 24, 30 |
| Lemma-free numerical search | 27,288 random incidence structures | **no exact solution** |

The control run matters: the same code that finds nothing for *k* = 5 does find real configurations when they exist. The configuration drawn above is one of the 64 it finds at *m* = 12.

### Reproduce it

Only Python 3 and NumPy are needed.

```bash
pip install numpy
cd code
python3 chiral_astral_search.py lemma   --mmax 300          # key lemma on all 9,022,397 cases
python3 chiral_astral_search.py search  --mmin 7 --mmax 54  # exhaustive search for k = 5
python3 chiral_astral_search.py steps   --mmin 7 --mmax 30  # every proof step on each candidate
python3 chiral_astral_search.py control --mmin 5 --mmax 30  # k = 4 control
```

## Repository contents

| Path | Contents |
|---|---|
| [`paper/chiral_astral.pdf`](paper/chiral_astral.pdf) | The preprint |
| [`paper/chiral_astral.tex`](paper/chiral_astral.tex) | LaTeX source (build with `pdflatex` twice) |
| [`paper/figures/tangents.pdf`](paper/figures/tangents.pdf) | Figure 1 of the paper |
| [`code/chiral_astral_search.py`](code/chiral_astral_search.py) | Script reproducing every computation in Section 5 |
| [`figures/`](figures) | Images for this page |

## Status

This is a preprint and has not yet been peer reviewed.

## Disclosure

An AI system (Claude, by Anthropic) assisted in finding the argument and in carrying out the computations, as stated in the paper's acknowledgments. The author has checked the work and takes full responsibility for its content.

## Citation

Use the **"Cite this repository"** button in the sidebar, or:

```bibtex
@misc{rizvi2026chiral,
  author = {Rizvi, Syed Hamzah},
  title  = {Tangents at roots of unity and the nonexistence of chiral astral
            k-configurations for every odd k >= 5, settling the cyclic case of
            Gr{\"u}nbaum's conjecture on astral 5-configurations},
  year   = {2026},
  note   = {Preprint},
  url    = {https://github.com/Axisstorm110/chiral-astral-configurations}
}
```

## License

The paper and its figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the code is licensed under the MIT License. See [`LICENSE`](LICENSE).
