# The all-ones probability under limited independence

**Shiwei Chen**<br>
Nanjing Tech University, Nanjing 211816, China<br>
[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) / [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)<br>
December 19, 2026 | DOI: [10.5281/zenodo.25415670](https://doi.org/10.5281/zenodo.25415670)

[Read the paper](main.pdf) &middot; [LaTeX source](main.tex) &middot; [Exact verifier](verify_certificates.py) &middot; [Citation](CITATION.cff)

How large can the probability of the all-ones string be if every set
of at most $k$ bits must have the Bernoulli product law of bias $p$?
Write $M(n,k,p)$ for the optimum. Degree zero imposes only total mass.
For $0<p<1$, put $q=1-p$, $d=n-k$, $m=\lfloor k/2\rfloor$ and $L=d+2m$.

$$
F_j=\Pr\{\mathrm{Bin}(d+2j,q)\le j\},\qquad
U=\frac{p^n}{\max_{0\le j\le m} F_j},\qquad B=\frac{p^n}{F_m}.
$$

The square bound $B$ and its conditioned consequence $U$ follow from
[Benjamini, Gurel-Gurevich and Peled, Theorem 23](https://arxiv.org/abs/1201.3261).
The paper proves an exact reduction of the optimum and a uniform lower
bound. For example, at $(n,k,p)=(12,8,1/4)$ one obtains

$$
M=7/655360 < U=1/77824 < B=1/46666.
$$

## Results

| Statement | Conclusion | Proof |
| --- | --- | --- |
| Theorem 1 | Every maximizing $J$ gives $M(n,k,p)=p^{k-2J}M(d+2J,2J,p)$, including ties. At fixed $p<1/2$ the first stable length of $M/p^n$ lies within $O_p(\sqrt d)$ below $d/(q-p)$. | Sections 2, 3, 6 |
| Theorem 2 | $U/512\le M\le U$ for all biases and degrees. This is an error of at most nine bits in the log probability. | Sections 4, 5 |
| Theorem 3 | The rate changes at $k/n=2\min(p,q)$. The dual zero laws separate above that threshold. The reflected excess has a three-halves onset. At small degrees $B/M=1+O(m/(Lpq))$, and the first-order one-sided perturbation cost is attained by integer rounding. | Sections 5, 7, 8, 9 |
| Theorem 4 | For fair bits and $M_r=\sum_{j=0}^r\binom nj$, the product $M(n,2r,1/2)M_r$ lies in $[1/4,1]$ and is $1-O(r/n)$ for $r=o(n)$. | Section 10 |

For $p<q$ and $d\ge1$, the earliest maximizing index is the smaller of
$m$ and $J_0=\max(0,\lceil p(d-1)/(q-p)\rceil-1)$.
The first stable length is at most $d+2J_0<d/(q-p)$.
At $d=0$ use $J=0$. At $p\ge q$ and $d\ge1$ one can use $J=m$.

**COMPLETE PROOF** applies to the mathematical statements as scoped in
the manuscript. The finite computations are independent checks.
**COUNTEREXAMPLE** applies to the prediction that $B$ always has the
correct exponential rate. At $p=1/4$ and $k/n\to3/4$ the loss is
$D(3/8\Vert1/4)>0$ per bit in natural logarithms.

The fair-bit result sharpens the guarantee for the matched query power
of the C4 linear program in [Shen and Choi, *Oracle Distillation*](https://arxiv.org/abs/2609.31596).
It gives no closed-form preparation procedure.

**OPEN** questions include exact general ratios, similarity of primal
laws, optimal universal constants and a finite-size scaling limit for
the reflected excess. Section 11 discusses the scope of the answers to
[Peled, Yadin and Yehudayoff, Section 6](https://arxiv.org/abs/0801.0059v3).

## Reproduce the checks

Use Python 3.9 or newer. The verifier uses the standard library, exact
integers and rational arithmetic. It requires no network access.

| Command | Exit | Expected outcome |
| --- | ---: | --- |
| `python -B verify_certificates.py` | 0 | All assertions pass before any success report. |
| `python -O verify_certificates.py` | 1 | The guard rejects disabled assertions. |
| `python -B verify_certificates.py --mutate` | 1 | Witness BLA-1 first fails at moment 8 with residual `360855/2136997888`. |
| `python -B verify_certificates.py --unknown-flag` | 2 | Invalid invocation produces a usage message. |

The conditioning grid uses all $1\le d\le12$ and $0\le2m\le16-d$,
all reduced fractions in $(0,1)$ of denominator at most ten, and all
tie biases $i/(d+2i-1)$ with $1\le2i\le16-d$.

| Case | Checked quantities |
| --- | --- |
| LP | 630 triples, 6,888 paired vertices, primal interpolation and binomial moments |
| REDUCE | 2,145 triples, 135,278 products, 145 ties, 487 cases with largest maximizer below the cap, 1,361 strict gaps $M<U$ |
| EXTREME | 720 triples, 15,492 products, including biases $1/1000003$ and $1-1/1000003$ |
| FAIR | 121 pairs through $n=20$, 28,656 products |
| GRAM, STRIP | 1,180 matrix entries, 152 rational pivots, 37 central and 1,062 other cases |
| PLATEAU | Four infinite-tail certificates, including $d=4$, $p=1/4$ with $M/p^n=896/5$ from length six |
| SHIFT, GAPS | 2,306 root patterns and 6,480 inequalities at erased sites |
| BLA, EDGE-MOM, EDGE | Six auxiliary laws, 113 moments, 52 contact moments, a fair midpoint at length 4,096 and $B/U>50$ at length 96 |

Selected exact values of $M(n,2r,1/2)M_r$ follow. The verifier prints
longer rows for $n=16,20$ as well.

| $n$ | $r=0$ | $r=1$ | $r=2$ | $r=3$ | $r=4$ | $r=5$ | $r=6$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | 5/6 | 11/16 | | | | |
| 8 | 1 | 9/10 | 37/40 | 93/112 | 163/256 | | |
| 12 | 1 | 13/14 | 869/960 | 299/378 | 2779/3520 | 2379/2816 | 1255/2048 |

## Build and integrity

Run `tectonic --keep-logs main.tex` or run `pdflatex -interaction=nonstopmode -halt-on-error main.tex`
twice for cross-references. The bibliography is embedded. The source
uses T1 encoding and Latin Modern. The distributed PDF was built with
Tectonic 0.17.0.

From an unchanged checkout, `sha256sum -c SHA256SUMS.txt` checks every
tracked file except the manifest itself. A local rebuild may change
PDF metadata.

## Citation and license

Shiwei Chen, *The all-ones probability under limited independence*,
manuscript, December 19, 2026. See [CITATION.cff](CITATION.cff).

[Repository](https://github.com/shiwei-math/kwise-independence-all-ones-sharp) &middot; [MIT license](LICENSE)
