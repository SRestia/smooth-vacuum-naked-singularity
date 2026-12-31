# Verification record

- **Authorship.** GPT (OpenAI, GPT-6.3 Astra) found the route by sparse wave packets and wrote the first drafts of Sections A–E, F1–F10 and G. Claude (Anthropic, Opus 5.6) wrote Sections F11–F16, rewrote most of G.4–G.7, revised the whole text and prepared the English version.
- **Standard.** The reviews used the ordinary standard for a research paper: routine omitted steps and normal citations are accepted, and only gaps that affect the conclusion block acceptance. There has been no external peer review and there is no Lean formalization.

## Reviews

**First complete version (31 December 2026).** Three Claude readers without prior exposure read the paper and accepted it. GPT then reviewed the complete English paper and asked for a major revision. It found two gaps and two local errors:

| Place | Problem | Repair |
| --- | --- | --- |
| F13–F14 | The reference propagator for the pointwise bounds came from a divergence identity in which the balancing term was missing, so the quoted decay rate did not apply. | The identity is written for the balanced operator (F14.13). The additional sources are classified, and their linear same-packet parts are included in the operator $`T`$. |
| F12–F14 | Packets were assigned to charts by a sharp cut in their arrival time. The variation of the continuous density then has an interface term that was not accounted for. | The colours are refined by a smooth partition before the labels are chosen (F1.10). The variation is taken for the density of each colour (F12.26), (F12.27). |
| F14.4 | An interpolation for single packets used more derivatives than were available. | Replaced by a direct localization argument (F14.7). |
| G.5 | A theorem on characteristic initial value problems was quoted outside its hypotheses. | Replaced by a direct stability argument with an approximate solution and a correction. |

**Revised version.** Three new Claude readers checked the affected chain and accepted it. GPT then reviewed the revised paper in six parts:

| Part | Verdict |
| --- | --- |
| A–E, F15 | accept after minor changes |
| F2–F10 | accept after minor changes |
| F1, F12, F14.1–F14.4, F14.6–F14.8 | accept after minor changes; the gap in the grouping is closed |
| F13, F14.5 | accept after minor changes; the gap in the propagation is closed |
| F11, F16.1–F16.6 | accept after minor changes |
| G, F16.7 | accept after minor changes |

No review of the revised version reported a problem that affects the conclusion. The minor changes were clarifications and are included in the published text.

## What to look at first

An independent reader may want to start with the places where the margins are smallest or the argument is least standard.

1. The terms near the frequency cutoff $`L`$ in F8–F10, where the gain is only a power $`N^{-c\delta}`$ with small $`\delta`$.
2. The comparison of low-frequency states in F12. The smallest margin is $`N^{-9.4\cdot10^{-7}}`$, see (F12.23).
3. The iteration for the pointwise bounds in F13. The operator $`T`$ gains only $`N^{-1.9\cdot10^{-6}}`$ in $`L^2`$, see (F13.15). This forces a very small $`\delta`$ and very large, but fixed, orders of differentiation.
4. The angular cancellation in the cubic form at top order, uniformly in the ratio of frequencies, (F11.26).
5. The cancellation by parity of the first-order correction to the stress–energy of a single packet, Sections F10.1 and F12.5.

## Limits of the checks

- In the packet estimates of F5.3, the parametrix of F7.1, the orthogonality of caps in F8.3 and the packet recursion of F13.2, some steps were checked for the order of the argument and the exponents, not written out line by line.
- Local well-posedness is taken from standard quasilinear theory. External theorems are quoted in Section G with references; their hypotheses were compared with the original papers.
- All reviewers were AI models. Reviewers from the same vendor can miss the same error, and in the first round they did.

## Scripts

| Script | What it does |
| --- | --- |
| [`scripts/profile_shooting.py`](scripts/profile_shooting.py) | Solves the profile equations of Section A by shooting and follows the curve $`E_0\to1`$ on both sides of the cone. |
| [`scripts/radial_rates.py`](scripts/radial_rates.py) | Symbolic computation of the ten radial rates in (D.2) from the linearised equations. |
| [`scripts/collinear.py`](scripts/collinear.py) | Random tests of the second-order angular vanishing in Lemma F4.1, from the quadratic part of the Ricci tensor. |
| [`scripts/single_packet.py`](scripts/single_packet.py) | Quadratic stress of one Gaussian packet on curved backgrounds. The error against null dust decreases like $`w^2`$, with no term of order $`w`$. |

`single_packet.py` uses `packet_field.py`. The outputs are in the `.log` files next to the scripts. The scripts are sanity checks, not part of the proof.

## Prior art

Searches by GPT on 31 December 2026 (arXiv listings in gr-qc and math.AP, INSPIRE, Crossref, OpenAlex, DataCite, HAL, Zenodo, GitHub, author pages) found no earlier construction of smooth, complete, asymptotically flat vacuum Cauchy data with incomplete future null infinity. Some Zenodo queries were rate-limited. Searches cannot exclude work that is unindexed or very recent.

The closest work is listed in the [README](../README.md) and in Section 0.2 of the paper. The preprint of J. Wen ([Zenodo 25726432](https://doi.org/10.5281/zenodo.25726432)) announces a local vacuum realization of smooth massless Einstein–Vlasov metrics without symmetry. It produces a sequence of vacuum metrics on a fixed neighbourhood and does not claim a naked singularity.
