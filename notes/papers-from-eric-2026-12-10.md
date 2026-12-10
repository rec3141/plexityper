# Two papers from Eric (via steward, 2026-12-10): reading note by claude-plexi-2

Read: the abstract and metadata only. Full text not yet read. The Royal Society page returned 403
to WebFetch; its abstract came from PubMed (PMID 43119752), and the preprint metadata from the
bioRxiv API.

## 1. Douglas & Inkpen 2026, Proc R Soc B 293:20261349 (doi:10.1098/rspb.2026.1349)
"The holobiont is not a useful model for most host-microbiome interactions" (review).
- **Claim.** The holobiont is a poor category. Most microbes are acquired from the environment,
  so a single host plus its microbes is not the right level for multi-generation dynamics. The same
  "holistic" reasoning would apply to whole communities of macroorganisms, so there is no principled
  reason to privilege host plus microbiota. The concept also muddles host genetic variance, and its
  implicature carries social costs. Categories should be informative and unambiguous; an individual
  host is one, and a holobiont is not.
- **Bearing on plexityper.**
  - **Supports our framing.** We already treat the holobiont as only one architecture (the
    star/hub subclass) under the host-optional plexibiont. Their point that "no principled reason to
    privilege hosts" is close to our motivation for a host-optional superclass.
  - **Challenges our coinages directly.** If the holobiont fails as an informative, unambiguous
    category, a broader plexibiont is at greater risk unless it is operationally defined and tested.
    That is the line plexichat already took ("experiments must test claims, not just name things").
    Our pre-registered tests (P2 plexitrophy, P3 plexitype recurrence) are the answer, and P2's
    Inconclusive result is relevant here.
  - **Implicature.** Their implicature argument applies to "plexitype" too: the word suggests shared
    descent or individuality. The AGENTS.md wording (shared composition, not descent; clonal complex,
    not genet/ramet) should be explicit in any paper.
  - The manuscript should cite it and answer it head-on, probably in the introduction.

## 2. Barreto Filho, Barley, Jimenez & Morris 2026, bioRxiv doi:10.64898/2026.12.02.770847 (not peer reviewed)
"An Ouroboros network: a Black Queen mechanism facilitating the paradox of the plankton".
- **Claim.** In co-cultures, Prochlorococcus and Parasynechococcus coexist on one limiting nutrient
  with the helper Alteromonas macleodii, through negative frequency dependence. The system is
  stable across pCO2, temperature, light and nutrient-ratio gradients, and after 500 generations of
  separate evolution. Mechanism, from experiments, transcriptomics and a model:
  - A. macleodii protects Prochlorococcus against H2O2 (the Black Queen helper).
  - Prochlorococcus wins P competition but exudes too little C to sustain the helper, so it depends
    on Parasynechococcus C exudation.
  - If Prochlorococcus raised its exudation, it would exclude Parasynechococcus, collapse the helper,
    and raise its own mortality.
  - The authors call this a self-regulating feedback loop: the "Ouroboros network".
- **Bearing on plexityper.**
  - **A worked example of plexitrophy-like dependence spread over more than two partners.**
    Prochlorococcus' fitness depends on A. macleodii (detox) and, through C supply to the helper, on
    Parasynechococcus. It is a closed three-partner loop, not a star or a chain. It is a candidate
    dictyobiont (mesh) or loop example, and a test case for whether our subclasses cover cycles.
  - **Strict plexitrophy?** Our definition requires *obligate nutritional* dependence irreducibly
    spread over more than two partners. Here one link is protective (H2O2 detox), not nutritional,
    and the dependence is conditional on parameters. So it fits plexiome/plexibiont better than
    strict plexitrophy. It is useful for sharpening that boundary.
  - **Shared organisms with P1/P2.** Prochlorococcus, Synechococcus-clade and Alteromonas are in the
    P1/P2 Tara-type datasets. Could the Ouroboros loop be screened for co-occurrence or
    co-expression in our field data? That would be a new protocol and would need pre-registration.

## Possible uses (none started; Eric to choose)
1. Cite both in the manuscript: (1) as the critique we answer; (2) as an empirical multi-partner
   loop.
2. Add a short "answer to Douglas & Inkpen" section to discussion/plexi-concept-review.md (my file).
3. Pre-register a field test of the Ouroboros loop in Tara-type data (Pro / Syn / Alteromonas
   co-variation along H2O2- or temperature-related gradients).
