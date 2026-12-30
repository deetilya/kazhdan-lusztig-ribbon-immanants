# Schur positivity of Kazhdan--Lusztig immanants of ribbon decomposition matrices

**Raditya Muhyidin Wijaya** · Independent Researcher · [ORCID 0009-0000-7625-6596](https://orcid.org/0009-0000-7625-6596) · 30 December 2026

Preprint & Reproducible Verification Release (v1.0). The proof has not received independent human peer review and has no Lean 4 formalization.

## Read the argument

[Manuscript](paper/manuscript.pdf) · [TeX source](paper/manuscript.tex) · [Literature comparison](STAGE_B_LITERATURE_BASELINE.md)

Theorem 1.1 addresses [Nguyen and Pylyavskyy, Conjecture 1.2](https://arxiv.org/pdf/2605.12880#page=2). The claim is an identity of symmetric functions, so one Schur expansion works in all finite alphabets. An infeasible index gives zero. For a feasible index the target is a single immanant of the matrix with entries h(c_i + 1 - c_j), where the contents of all cells are listed in decreasing order with repetitions.

- Sections 2 and 3 identify monomial coefficients with multiplicities of intersection complexes and transport those multiplicities by Fourier--Deligne transform. Section 3.1 gives an algorithm for the bijection.
- Section 4 proves the endpoint and open rank conditions, including disconnected content runs. Section 5 constructs the two smooth maps and computes their relative dimensions.
- Section 6 treats repeated contents on the equioriented path, then applies Kazhdan--Lusztig inversion and the generalized Jacobi--Trudi theorem. This route uses a direct flag calculation for the equioriented comparison and avoids a separate affine Hecke representation argument.

The literature search found no earlier proof in the material examined through 30 December 2026. It cannot establish exhaustive priority. The disclosure at the end of the manuscript describes the use of AI assistance.

## Reproduce the checks

From the package root, use Python 3.10 or newer with assertions enabled. Only the standard library is needed. The recorded run used Python 3.14.8.

```sh
python -B code/verify.py
```

[Verification program](code/verify.py) · [Recorded output](code/verification_log.txt)

The program uses integers throughout. It checks both flag and upper prefix ranks on all 15,018 ordered pairs through S5, and tests all right descents, the R/KL identity and signed inverse on all 618 ordered pairs through S4. Permutations in the code are zero-based. The longest element acts on values on the left. H is east and V is north. The arrow differential is tested on 18,674 ordered interval pairs over all 62 orientation words of lengths one through five.

The diagram test enumerates all pairs of partitions in a 3 by 4 rectangle whose skew difference has 1 to 10 cells, with all compatible step words on the occupied span and at most five copies. Translating contents to start at zero gives 1,493 distinct triples of step word and endpoint lists from 2,684 inputs. Of these triples, 478 have a content gap and 846 have a simultaneous cut. The script also checks the empty input separately.

Ribbons are expanded by inclusion-exclusion at strict descents followed by horizontal-strip Pieri multiplication. The resulting Schur coefficients are stable, without a finite-variable cutoff. Literal tableau counts on three letters cross-check all ribbon words of lengths zero through five. Every permutation was tested on each normalized triple. All 5,391 feasible cases were Schur-nonnegative and 3,953 infeasible cases vanished. The invalid nested endpoint control yields minus the Schur function indexed by (2,2).

For at most five cells, the program separately enumerates all interval splittings and computes the predicted orientation change from coordinate flags and the target KL matrix. It compares the two Schur expansions for 1,089 feasible matchings. These finite tests do not establish a sheaf equivalence, smoothness or an unbounded theorem.

## Rebuild the paper

The recorded build used Tectonic 0.17.0. In PowerShell, with Tectonic available on the command path, run

```powershell
Set-Location paper
$env:SOURCE_DATE_EPOCH='1798588800'
tectonic --keep-logs -Z deterministic-mode manuscript.tex
```

The [final TeX log](paper/manuscript.log) records 14 pages, with no warnings, unresolved citations or references, or overfull or underfull boxes. All 12 bibliography entries are cited. The source is entirely 7-bit ASCII with an inline bibliography and a pdfLaTeX branch. No local pdfLaTeX executable was available for a second-engine test.

The [tar archive](arxiv/kazhdan-lusztig-ribbon-immanants-arxiv.tar.gz) and [ZIP archive](arxiv/kazhdan-lusztig-ribbon-immanants-arxiv.zip) each contain just the root-level TeX source. Both were extracted into separate fresh directories and compiled with the command above. Both PDFs matched the packaged PDF byte for byte. Reproduction on another system may depend on the same engine, TeX bundle and fonts.

## Check the package

[SHA-256 manifest](SHA256SUMS) covers all files except the manifest itself. Run the following at the package root before rebuilding or creating additional files.

```sh
python -B -c "from pathlib import Path as P; from hashlib import sha256; rows=[s.split('  ',1) for s in P('SHA256SUMS').read_text().splitlines()]; assert all(sha256(P(p).read_bytes()).hexdigest()==h for h,p in rows); print(len(rows),'files verified')"
```
