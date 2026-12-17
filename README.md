# Locally PSD matrices and the real GTZ conjecture

This repository contains computer-assisted proofs of four sharp spectral bounds for locally positive semidefinite matrices and two sharp column-selection bounds for the real Goreinov–Tyrtyshnikov–Zamarashkin (GTZ) conjecture. A third GTZ case follows by duality.

Each case pairs a written proof with executable checks. The papers explain why the finite calculations suffice. The verifiers check the constructions and certificates with exact arithmetic. Numerical optimization, linear programming (LP) and sum-of-squares (SOS) relaxations helped find the certificates.

## Companion paper

Jose Acevedo, Grigoriy Blekherman, Sebastian Debus, Seokbin Lee, and Cordian Riener. *[Eigenvalues of locally positive semidefinite matrices: Frames, Grassmannians, Graphs, and the GTZ Conjecture](https://arxiv.org/abs/2612.26932)*. arXiv:2612.26932 [math.RA] (2026). [PDF](https://arxiv.org/pdf/2612.26932)

The paper cites this repository as [reference 24](https://arxiv.org/html/2612.26932v1#bib.bib37). The theorem links below refer to the version posted on December 16, 2026.

## Locally PSD spectra

A real symmetric matrix is $d$-locally PSD if every principal submatrix of order at most $d$ is positive semidefinite. Let $t_{n,d,k}$ be the smallest real $t$ for which a $d$-locally PSD matrix has spectrum consisting of $n-k$ copies of $1$ and $k$ copies of $t$. For each case below, the feasible values are exactly $t\geq t_{n,d,k}$.

| $(n,d,k)$ | $t_{n,d,k}$ | Attaining construction | Certificate or argument | References |
|---|---|---|---|---|
| $(5,2,2)$ | $-2/5$ | House | Degree-eight integer certificate with 24,310 coefficients | [Theorem 3.14](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem14) · [Proof](locally-psd/5-2-2/proof.pdf) · [Verification](locally-psd/5-2-2/verification) |
| $(6,2,2)$ | $-2/3$ | Rectangle | Degree-six integer certificate with 38,760 coefficients | [Theorem 3.15](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem15) · [Proof](locally-psd/6-2-2/proof.pdf) · [Verification](locally-psd/6-2-2/verification) |
| $(6,3,2)$ | $\sqrt{3}-2$ | Doubled Triangle | Independent degree-eight SOS and degree-six chamber identities | [Theorem 3.16](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem16) · [Proof](locally-psd/6-3-2/proof.pdf) · [Verification](locally-psd/6-3-2/verification) |
| $(6,3,3)$ | $4\sqrt{5}-9$ | Icosahedral real ETF | Plücker sign patterns, rational transport certificates and a sharp product inequality | [Theorem 3.17](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem17) · [Proof](locally-psd/6-3-3/proof.pdf) · [Verification](locally-psd/6-3-3/verification) |

The House and Rectangle describe the polygons traced by the complex edge vectors in the two $d=2$ cases. The Icosahedral real equiangular tight frame (ETF) consists of six unit vectors, one along each axis through a pair of opposite icosahedron vertices. Every pair has absolute inner product $1/\sqrt{5}$.

Each proof gives a matrix attaining the endpoint and excludes every smaller value. To see why all larger values work, interpolate the attaining matrix with the identity up to $t=1$. For $t\geq 1$, a diagonal matrix suffices.

## Real GTZ conjecture

Let $U$ be a real $k\times n$ matrix with orthonormal rows. The conjecture asks whether one can always select a set $S$ of $k$ columns such that the square submatrix $U_S$ satisfies $\sigma_{\min}(U_S)\geq 1/\sqrt{n}$. The following bounds are sharp.

The proofs and verification scripts use the transposed convention. Selecting rows of $U^\top$ gives the transpose of the selected column block $U_S$, which has the same singular values.

| $(n,k)$ | Guaranteed smallest singular value | References |
|---|---|---|
| $(6,3)$ | $1/\sqrt{6}$ | [Theorem 3.30](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem30) · [Proof](gtz/6-3/proof.pdf) · [Verification](gtz/6-3/verification) |
| $(7,3)$ | $1/\sqrt{7}$ | [Theorem 3.31](https://arxiv.org/html/2612.26932v1#S3.Thmtheorem31) · [Proof](gtz/7-3/proof.pdf) · [Supporting lemmas](gtz/7-3/supplements) · [Verification](gtz/7-3/verification) |
| $(7,4)$ | $1/\sqrt{7}$ | Follows from $(7,3)$ by complementary column selection |

For **six columns**, rational linear certificates exclude 192 of 194 symmetry classes of possible counterexamples. Polynomial certificates of degrees six and ten exclude the other two.

For **seven columns**, linear and polynomial certificates exclude 602 of 604 classes. The empty and singleton families of marked triples reduce to three coordinate charts. Interval bounds, local polynomial estimates and signed Plücker LP certificates exclude all 4,230,801 final leaves of the subdivision. The [recorded full replay](gtz/7-3/verification/records/replay.json) gives the counts for each stage. Earlier reports in the supplements describe the intermediate reductions.

**Duality.** Stack $n-k$ orthonormal rows $V$ below $U$ to form an orthogonal matrix. For complementary column sets $S$ and $S^c$, the matrices $U_SU_S^\top=I_k-U_{S^c}U_{S^c}^\top$ and $V_{S^c}^\top V_{S^c}=I_{n-k}-U_{S^c}^\top U_{S^c}$ have the same least eigenvalue. Thus the selected blocks have identical smallest singular values. This transfers both the bound and sharpness to $(7,4)$ without another computation.

## Why Plücker coordinates appear

Both problems can be expressed using a rank-$k$ orthogonal projection $P=U^\top U$. The spectral problem studies principal blocks of $I+(t-1)P$, while GTZ asks for a principal block of $P$ with a large least eigenvalue. The maximal minors $p_I=\det U_I$ are Plücker coordinates. Their squares turn determinant tests into linear inequalities, and polynomial relations among the signed minors impose additional constraints.

## Human and AI contributions

The Plücker coordinate formulation of both problems is joint work by Jose Acevedo, Grigoriy Blekherman, Sebastian Debus, Seokbin Lee, and Cordian Riener. Seokbin Lee, the fourth author, used ChatGPT 6.2 and ChatGPT 6.3 Astra to find infeasibility certificates for all six cases. This repository reflects that collaboration between humans and AI.

Lee also used ChatGPT 6.3 Astra to organize the repository and draft this README, then made minor edits to the draft.

## Running the verifiers

Run the commands below from the repository root with Python 3.11 or newer and assertions enabled. Only the $(5,2,2)$ attainment check needs SymPy. The other Python checks use the standard library.

~~~sh
python -m pip install sympy
python -B locally-psd/5-2-2/verification/verify_all.py
python -B locally-psd/6-2-2/verification/verify_all.py
python -B locally-psd/6-3-2/verification/verify_all.py
python -B locally-psd/6-3-3/verification/verify_all.py
python -B gtz/6-3/verification/verify_all.py
~~~

For **GTZ (7,3)**, keep the adjacent six-row directory in place. The short check verifies file hashes, the attaining construction, the initial inequalities, a worked box, and the counts and transfers in the saved record. It skips regeneration of the proof trees.

~~~sh
python -B -S gtz/7-3/verification/verify_all.py --check-record
~~~

The full replay also requires a C++17 compiler with signed 128-bit integer support, such as GCC, and several GB of temporary disk space. The original six-worker run took about 40 minutes. Adjust the worker count as needed, and use `--cxx` to select a compiler other than `g++`.

~~~sh
python -B -S gtz/7-3/verification/verify_all.py --jobs 6
~~~

The [file map](gtz/7-3/verification/layout.json) reconstructs the paths encoded in the original proof trees in a temporary directory. It shares identical inputs across stages. The saved replay refers to the [original manifest](gtz/7-3/verification/records/original_manifest.json). A new run verifies the curated inputs and can save its own record with `--receipt new-result.json`. Keep Git's file attributes intact so that line endings preserve the certificate hashes.

Each case includes the LaTeX source beside its PDF. To rebuild a paper, run `tectonic proof.tex` in its case directory.
