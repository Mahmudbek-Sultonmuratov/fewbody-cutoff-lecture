# Cutoff (in)dependence in few-body quantum systems

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Mahmudbek-Sultonmuratov/fewbody-cutoff-lecture/blob/main/lecture.ipynb)

**Mahmudbek Sultonmuratov** (student ID 260890) · Scientific Programming for Physics · final assignment, one-hour notebook lecture (Route A: paper reproduction)

## Summary

A contact (zero-range) interaction between particles is only computable after it is *regularized*, here by a
Gaussian whose width is set by a cutoff λ. The interaction strength must then be *renormalized*: retuned for
every λ so that one measured quantity, the dimer binding energy, stays fixed. Other observables should then
hardly depend on λ. This lecture reproduces the 2-body part of Mondal, Goswami, Raha and Kirscher,
*Scale-(in)dependence in quantum 4-body scattering* (arXiv:2411.00386): we compute the running coupling c(λ),
the scattering length a₂, the effective range, the potential range and the dimer size, check them against an
analytic benchmark and a convergence study, and compare with the paper. We then re-analyse the paper's
4-body results (Table II) with their uncertainties to quantify how cutoff-independent they are.

## How to run

**On Colab:** click the badge above, then *Runtime → Run all*. The first cell downloads this repository
and installs the pinned packages. The whole notebook runs in well under a minute.

**Locally** (Python ≥ 3.10):

```bash
git clone https://github.com/Mahmudbek-Sultonmuratov/fewbody-cutoff-lecture.git
cd fewbody-cutoff-lecture
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab lecture.ipynb          # then Run -> Run All Cells
pytest -q                          # automated tests
python tools/check_notebook.py     # checks the assignment's formal rules
```

## Repository layout

```
lecture.ipynb              the lecture (outputs cleared; "Run all" works)
lecture_executed.html      the same notebook with all outputs, for reading without Python
solutions.ipynb            solutions to the Section 7 audience exercises
src/fewbody/
  constants.py             physical constants, PaperParams and Grid dataclasses
  twobody.py               finite-difference solver, renormalization, scattering length, phase shifts
  benchmarks.py            finite square well: exact bound state and scattering length
  paper_data.py            Table II parser, loader and cutoff-consistency statistics
  variational.py           Gaussian variational basis (stretch exercise)
  plotting.py              projector-friendly style and the larger figures
tests/                     pytest versions of the notebook's checks
data/                      Table II (raw transcription + generated numeric CSV), see data/README.md
tools/check_notebook.py    automated check of the assignment rules
docs/                      speaker notes, Q&A preparation, code walkthrough
```

## Source

S. Mondal, R. Goswami, U. Raha, J. Kirscher, *Scale-(in)dependence in quantum 4-body scattering*,
arXiv:2411.00386 [nucl-th] (2024), https://arxiv.org/abs/2411.00386

## Licences

- **Code** in this repository: MIT licence, see `LICENSE`.
- **Data:** the values in `data/` are transcribed from Table II of the paper above, which is distributed on
  arXiv under the Creative Commons Attribution 4.0 licence (CC BY 4.0). They are reproduced unchanged,
  with citation, for educational purposes.
- No third-party code is reused. The notebook uses NumPy, SciPy, pandas and Matplotlib as libraries.

## Use of AI assistants

I chose the paper and the scope of the project, made the design decisions, checked the results against the
paper and the analytic benchmarks, and I present and answer for the lecture. I used AI assistants as follows:

- **Claude (claude.ai chat):** discussing the physics of the paper and planning the project.
- **Claude Code:** help writing the code in `src/`, the tests in `tests/`, drafts of the notebooks
  (`lecture.ipynb`, `solutions.ipynb`), `tools/check_notebook.py`, the transcription of Table II
  (checked by me against the paper), and drafts of the documents in `docs/` and this README.

All code and text were reviewed by me, and every number in the lecture is computed by the code.
