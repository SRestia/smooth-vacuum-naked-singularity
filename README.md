# Naked singularities from smooth asymptotically flat vacuum initial data (Pure)

**Status:** complete proof with a verification record. Reviewed by AI models from two vendors, not peer reviewed. No Lean formalization.

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读)  **110.1 · 6-medium** (Claude 109.2, GPT 111.0)
>
> The score is 2.1 points above 108 and 3.9 below 114, outside the two-point boundary bands.

We mark a solution **Pure** when our own original arguments resolve the central difficulty, the proof covers the full question, and our literature search found no earlier solution of the same scope.

The paper gives a proof of the following statement for the Einstein vacuum equations in $`3+1`$ dimensions with zero cosmological constant.

**Theorem.** There are $`C^\infty`$, complete, one-ended, strongly asymptotically flat vacuum initial data $`(h,k)`$ on $`\mathbb R^3`$ whose smooth maximal globally hyperbolic development has an incomplete future null infinity. The development contains an outgoing null hypersurface, with future complete generators and asymptotic to a standard Minkowski cone, and a generator $`p(s)`$ of it such that the maximal future affine length of the null geodesic starting at $`p(s)`$ in a transversal direction parallel along $`p`$ stays bounded as $`s\to\infty`$.

Strong asymptotic flatness and incompleteness of null infinity are taken from Definitions 4 and 1.2 of Y. Shlapentokh-Rothman's survey ([Comptes Rendus Mécanique 353 (2025), 379–410](https://doi.org/10.5802/crmeca.284)). The theorem concerns the smooth case of question (2) at the end of Section 4 there.

**Previously known and scope:**
- *Vacuum examples of lower regularity.* Rodnianski–Shlapentokh-Rothman ([arXiv:1912.08478](https://arxiv.org/abs/1912.08478)) and Shlapentokh-Rothman ([arXiv:2204.09891](https://arxiv.org/abs/2204.09891)) constructed vacuum naked singularities from characteristic data; the solutions are $`C^{1,s}`$ across the past light cone of the singularity.
- *Matter.* Christodoulou constructed examples for the spherically symmetric Einstein–scalar field system (1994) and proved that they are unstable (1999).
- *High-frequency waves as matter.* That weak limits of vacuum metrics can carry massless Vlasov matter goes back to Burnett (1989). Vacuum approximations of such solutions are due to Luk–Rodnianski, Touati and Huneau–Luk. A preprint of J. Wen dated 29 December 2026 ([Zenodo 25726432](https://doi.org/10.5281/zenodo.25726432)) announces the local statement without symmetry. This idea is not new here.
- *New here:* one smooth vacuum solution that follows homothetic Einstein–Vlasov solutions on infinitely many scales, with parameters chosen so that the metric is $`C^\infty`$ at every positive scale, and the passage from it to smooth asymptotically flat Cauchy data.
- *Not covered:* the result is an example. It does not address the genericity statement in weak cosmic censorship, extensions that are not globally hyperbolic, or blow-up of curvature along the receiving light rays.

[Zenodo (DOI 10.5281/zenodo.25821021)](https://doi.org/10.5281/zenodo.25821021) · [Paper (PDF)](paper/smooth-vacuum-naked-singularity.pdf) · [Manuscript (Markdown, by section)](manuscript/) · [Chinese original](manuscript/zh/) · [Verification record](verification/README.md)

## Outline

1. **Profiles (§A).** A curve of homothetic, spherically symmetric Einstein–massless Vlasov solutions along which the rate $`a`$ at which outgoing photons are compressed towards the past light cone tends to zero, while $`2m/r`$ stays bounded below there. A fixed profile has about $`2/a`$ derivatives at the cone, so letting $`a\to0`$ with depth is what makes smoothness possible.
2. **Reference solutions and linear theory (§§B–E).** Slowly varying solutions along this curve, the spectrum and finite-dimensional control of non-spherical low frequencies, and a one-sided right inverse of the constraints.
3. **Sparse wave packets (§§F1–F10).** Matter is replaced by packets of gravitational waves of frequency $`N`$ and width $`N^{-1/2}`$. Any two packets that meet have directions at least $`N^{-0.18}`$ apart. Interactions of different packets are then off resonance, and a packet does not interact with itself to leading order in a suitable gauge.
4. **Long-time estimates (§§F11–F16).** Top order, comparison with the linearised Einstein–Vlasov flow, pointwise bounds, the passage from the initial surface to the interior, a conservative auxiliary source located in the future of the singularity, and one bootstrap for all of them that is uniform in the depth.
5. **Null infinity (§G).** Small causal diamonds along the centre give a chain of signals without a common future event. A light ray that receives all of them must end in finite affine time. The exterior is completed to smooth asymptotically flat Cauchy data.

## What has and has not been checked

The first complete version was reviewed by GPT, which found two gaps and two local errors in the sections written last. They were repaired, and the revised paper was reviewed again: by three Claude readers for the affected chain, and by GPT in six parts that together cover the whole paper. None of these reviews reported a remaining problem that affects the conclusion; the minor points they raised are included here. The history, the places with the smallest margins, and the steps that were checked only for structure and exponents are listed in [verification/README.md](verification/README.md).

Reviews by AI models do not replace peer review. The proof is long and in places uses very small margins and very large, though fixed, orders of differentiation. Independent checking is welcome; the verification record says where to look first.

## Contributors

| | Contribution |
|---|---|
| **Shuo Zhang** (author, [ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)) | Selected the problem, designed the research process and its acceptance standards, and made the strategic decisions |
| **Claude** (Anthropic; Opus 5.6) | Parallel research rounds; completed the proof (§§F11–F16 and most of §G.4–G.7), revised and reviewed the whole text; English version; release |
| **GPT** (OpenAI; GPT-6.3 Astra) | Parallel research rounds; found the route by sparse packets and wrote the first drafts of §§A–E, F1–F10 and G; prior-art search; independent reviews of the complete paper |

## How to cite

Shuo Zhang, *Naked singularities from smooth asymptotically flat vacuum initial data*, preprint, version 1.0, Zenodo, 2026. [doi:10.5281/zenodo.25821021](https://doi.org/10.5281/zenodo.25821021) (all versions: [doi:10.5281/zenodo.25821020](https://doi.org/10.5281/zenodo.25821020)).

## Building the PDF

`paper/build.py` typesets the sections in `manuscript/` with pandoc and XeLaTeX.

    python paper/build.py
