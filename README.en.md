# The Inverse Henderson Problem

**Existence, Information and Quantitative Inversion**  
Yuchuan Shi · The Hong Kong University of Science and Technology (Guangzhou)  
Research correspondence · <yshi647@connect.hkust-gz.edu.cn>  
Six manuscripts in Chinese · v1.0.0 · Manuscript dated 19 December 2026 · [中文首页](README.md)

[Download v1.0.0](https://github.com/helpscott/henderson-inverse/releases/download/v1.0.0/Henderson-GitHub-v1.0.0.zip) · [Collected PDF](Henderson-six.pdf) · [Six BibTeX entries](citations/parts.bib) · [Reader’s guide](materials/Guide.md) · [Review priorities](materials/Review.md) · [Proof dependencies](materials/Dependencies.md) · [Reproduction guide](materials/BUILD.md)

> **Contributions and status**  
> Yuchuan Shi set the research direction, formulated the questions and organized the research process. AI performed the principal mathematical derivations, manuscript preparation and verification. The proofs are candidates awaiting independent review. The programs check specific finite calculations. See [AI use and limitations](AI-USE.md).

At a given temperature and density, when can a pair potential reproduce prescribed two-point statistics at equilibrium? If a solution exists, how much information does global recovery require? Which errors in the inferred potential can be controlled when observations are incomplete or inexact?

The collection studies stationary one-component continuum systems. Its starting point is the fixed-chemical-potential existence problem raised by [Frommer, Hanke and Jansen in Section VI](https://www.numerik.mathematik.uni-mainz.de/files/2019/11/henderson_final.pdf#page=7). The six manuscripts use different assumptions on input information, interaction classes and norms.

## Proposed results

| Manuscript and source | Scope of the proposed result | Offprint and citation |
|---|---|---|
| [I · Existence and maximum entropy](papers/01.md) | An existence criterion within a specified potential class. A hard-rod example separates uniqueness of an entropy maximizer from realization by an admissible pair potential. | [PDF 7–12](citations/01.pdf) · [BibTeX](citations/01.bib) |
| [II · Constructive inversion](papers/02.md) | With binned data and a promise of existence, two nested limits suffice. One limit fails in dimension one. Without the promise, joint decision and recovery require three nested limits in each fixed dimension. | [PDF 13–23](citations/02.pdf) · [BibTeX](citations/02.bib) |
| [III · Limits of local observation](papers/03.md) | A proposed obstruction to universal single-sequence global recovery for one-dimensional unit hard rods with continuous exterior interactions, an unknown field and arbitrarily precise local data. | [PDF 24–28](citations/03.pdf) · [BibTeX](citations/03.bib) |
| [IV · Thermodynamic information](papers/04.md) | With a solution and local function data, converging, eventually valid lower bounds on negative specific relative entropy suffice. The necessity direction for linear readings also relies on Appendix H. | [PDF 29–36](citations/04.pdf) · [BibTeX](citations/04.bib) |
| [V · Stability and finite windows](papers/05.md) | Weighted estimates, global integral instability and optimal error powers under additional low-density and moment conditions. | [PDF 37–48](citations/05.pdf) · [BibTeX](citations/05.bib) |
| [VI · Low-density inversion and IBI](papers/06.md) | Geometric convergence of exact iterative Boltzmann inversion from the potential of mean force under uniform bounds and sufficiently low density, with activity adjusted at each step. | [PDF 49–58](citations/06.pdf) · [BibTeX](citations/06.bib) |

The [entropy example](proofs/ME.md) is a direct entry into Part I. The lower bounds in Part II have a proof route independent of Part III. The latter targets a single true input and a fixed record of admissible answers. A finite-window worst case in Part V can change with the window. Section 9 of Part V compares the norms and perturbations with [Frommer and Hanke’s spectral analysis preprint](https://arxiv.org/abs/2612.28304).

The volume contains nine supporting proofs and three technical appendices on pages 59–166. Review priorities and references appear on pages 167–170. The proof of the second claim in Lemma H4 is outside this edition. Part IV uses only the first claim.

## Read and reproduce

Extract the repository. Open the [individual abstract and citation pages](citations/index.html) or the [offline reader](index.html) locally in a modern browser. The offline reader includes mathematical typesetting, search and links to source lines and PDF pages. Press `/` to search for `ME21`, `V.12` or `定理 Z1`. Use `引理 H3` for the lemma and `式 H3` for the equation. Each PDF offprint retains the original page numbers and has a separate reading note with an English summary and the locations of supporting arguments in the volume. The manuscripts, proofs and review notes are in Chinese.

Use Python 3.11 or newer with assertions enabled. The integrity check and seven smoke tests need only the standard library.

```sh
python3 -B tools/verify.py --strict
python3 -B checks/run.py smoke
```

To replay all 64 [base programs](checks/README.md) and eight [supplementary checks](verification/README.md) in a virtual environment on macOS or Linux, run

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B tools/verify.py --strict --run all --jobs 3
```

Matching the archived output establishes reproducibility for those inputs. Infinite-volume limits, uniform analytic estimates and the order of quantifiers require separate review. Please identify the version, manuscript, theorem or equation, assumptions and first disputed step when reporting an issue. For computational discrepancies include the exact command and environment.

## Citation

For an individual result, select the BibTeX entry in the corresponding row and add the theorem or equation number. For example, cite Part I, Theorem I.3 for the maximum-entropy counterexample. Use the collection entry below for work spanning several parts.

Yuchuan Shi. *Henderson 逆问题 · 存在性、信息与定量反演*. Six research manuscripts in Chinese, v1.0.0, 2026. Candidate proofs pending independent review. Please cite the relevant part and statement number.

[Citation metadata](CITATION.cff) · [BibTeX](CITATION.bib) · [Literature](materials/References.md) · [Rights](RIGHTS.md) · [Third-party materials](THIRD_PARTY.md)
