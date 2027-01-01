# Results: an exploratory test of C5 with a proxy variable (moralizing gods and the components of complexity)

**Question.** Do moralizing supernatural punishment and high gods concerned with morality (not C5 itself, but a variable close to it) go together more with *information integration* (writing, records, money) or with *political centralization* (administrative hierarchy, population/scale, administrative apparatus)?
The method, variables and decision rule were written in `preregistration.md` before the analysis. Code: `analysis.py`. All numbers: `results.json`. Figure: `../figures/fig5-data.png`. Data and licenses: `data-sources.md`.

## Short answer
- **What we measure.** Both dependent variables measure *moralism*, not the *unification* or *generality* of the conception of god. SCCS238/EA034 codes whether a high god is concerned with morality; Seshat MSP is a ten-item composite score of moralizing supernatural punishment and also covers impersonal (karma-like) punishment. The coding condition the book sets for C5 (henotheism, monolatry, summodeism and monotheism separately) is not met in these datasets. This analysis is therefore **an exploratory test with a proxy variable**; it does not count as evidence for or against C5.
- **By the preregistered decision rule**, only the information block passed the rule in the main models; the political block did not pass at all in SCCS, and in Seshat it missed the ΔAIC threshold by a narrow margin.
- **But this result is fragile:**
  1. Seshat's Info score also counts sacred texts and religious literature (partly circular). When these are removed, both blocks pass the rule; the political block is slightly ahead.
  2. In the preregistered Seshat clustering by language family, the political block is also significant (Wald p = 0.004). This result was not made sufficiently visible in the first summary.
  3. In SCCS, when hierarchy is entered as categorical or quadratic rather than linear, the political block also passes the rule (exploratory; in the categorical ordinal model LR = 17.1, df = 5, p = 0.004, ΔAIC +7.1). The hierarchy–moralizing-god relation has an inverted-U shape; most of the largest states (code 5: China, Japan, Vietnam, Thailand, Java, Rome…) score low on EA034. This is consistent with the measure rewarding the Abrahamic type.
  4. The world-religion control (not preregistered) pushes the information block below the threshold; but because the world-religion variable overlaps with the dependent variable almost by definition, this may also be overcontrol.
- **Verdict: these data cannot distinguish the two explanations.** With a measure that rewards the Abrahamic type, sheer population or territorial size does not explain the outcome; beyond that, no decision can be made between the information block and the political block. The reading "writing together with an administrative apparatus" was not in the preregistration; it is a hypothesis generated after seeing the data and must be tested with new data.
- **The preregistration was not deposited with an independent registry (OSF, AsPredicted);** the timestamp of `preregistration.md` is the author's own declaration.

## 1. SCCS (Standard Cross-Cultural Sample)
- **Sample:** the 167 societies of the 186-society sample with complete data on all variables; 75 language families (Glottolog).
- **Dependent variable:** High god (SCCS238 = EA034): absent 68, otiose 47, active but not moral 13, active and concerned with morality 39.
- **Descriptive table:** 66% (27/41) of the societies with true writing have a moralizing high god; among those without writing or with only mnemonic/non-written records the share is 9.5% (12/126). The relation with supralocal hierarchy is not linear: 8% in societies with no supralocal hierarchy, 61% with three levels, 17% with four levels (the largest states). This last value is consistent with Swanson's definition rewarding a god of the Abrahamic type (large states such as China or Japan score low on this definition).
- **Main model (preregistered; ordinal logistic, macro-area fixed effects):**

| Test | LR (df) | p | ΔAIC |
|---|---|---|---|
| Information block, political held fixed | 11.24 (2) | 0.004 | +7.2 (in favor of adding) |
| Political block, information held fixed | 0.71 (2) | 0.70 | −3.3 (against adding) |

AIC: controls only 395.3; +political 390.7; +information **380.2** (best); both 383.5.
Standardized coefficients (full model, log-odds): writing +0.77 (SE 0.25, p = 0.002; odds ratio per standard deviation ≈ 2.2), money +0.08 (p = 0.70), hierarchy −0.18 (p = 0.48), population +0.20 (p = 0.47). VIF ≤ 2.7 (multicollinearity is not a problem).
- **Binary model (moralizing god present/absent):** information LR = 26.6 (p < 0.001, ΔAIC +22.6); political LR = 2.1 (p = 0.35, ΔAIC −1.9). The odds ratio for writing is ≈ 5.3 per SD.
- **Galton control:** Wald test clustered by language family (binary model): information p = 0.001; political p = 0.24. In the ordinal model, a cluster bootstrap at the language-family level (300 replicates): information p = 0.043; political p = 0.82. The 95% interval of the writing coefficient is [0.09, 1.37]; it narrowly excludes zero.
- **Preregistered decision:** Only the information block makes a robust contribution → in favor of the thesis.
- **Control not in the preregistration (added afterwards):** 63 societies are under the influence of a world religion (Rosenblatt et al. 2011 coding). Among them the share with a moralizing god is 49%; among local religions, 8%.
  - With world religion added as a variable: information LR = 4.46 (p = 0.11, ΔAIC +0.5) → **falls below the rule's threshold**; political LR = 0.56 (p = 0.76). World-religion coefficient +1.88 (odds ratio ≈ 6.5).
  - In the 104 societies with local religions only: a moralizing god exists in only 8 societies, true writing in only 6. Neither block is significant (information p = 0.47; political p = 0.12). The power of this subsample is low in any case.
  - **Interpretation:** In SCCS, the link between writing and a moralizing god stems mostly from the two arriving by the same route, together with world religions. This finding does not contradict the idea that "information integration generalizes the god" (world religions themselves spread through information networks), but it does not prove it on its own either.

## 2. Seshat (Equinox-2020)
- **Sample:** 435 records belonging to 305 polities in 33 natural geographic areas (NGAs); 62 language families. MSP ≥ 0.5 in 47% of the records.
- **Dependent variable:** composite score of moralizing supernatural punishment (MSP; ten items, also covers impersonal punishment) ≥ 0.5. Controls: world region and time.
- **Main model (preregistered; binary logistic):**

| Test | LR (df) | p | ΔAIC |
|---|---|---|---|
| Information block, political held fixed | 19.18 (2) | < 0.001 | +15.2 |
| Political block, information held fixed | 11.62 (5) | 0.040 | +1.6 (below the threshold of 2) |

AIC: controls only 315.2; +political 225.9; +information 212.4; both **210.8**.
Coefficients (standardized, full model): Info +1.86 (p < 0.001; odds ratio ≈ 6.4), Gov (administrative apparatus) +1.25 (p = 0.004; ≈ 3.5), Hier +0.30 (p = 0.58), Pop +0.01 (p = 0.99), Terr −0.79 (p = 0.18), Cap −0.16 (p = 0.77), Money +0.21 (p = 0.56).
- **Multicollinearity:** In Seshat the blocks are entangled: the rank correlation between Info and Hier/Gov/Pop/Cap is 0.80–0.83; the VIF of Pop is 14. The decomposition is therefore fragile.
- **Galton control:** Wald clustered by NGA: information p = 0.003, political p = 0.078. **Clustered by language family (in the preregistration): information p = 0.002, political p = 0.004; that is, by this definition both blocks are robust.** The preregistered rule's definition of "robust" did not specify which clustering level would be decisive; if the NGA level is chosen, the political block is not robust; if the language-family level is chosen, it is.
- **Preregistered robustness tests:**
  - Continuous MSP (linear, clustered by NGA): information LR = 56.0 (ΔAIC +52), NGA-Wald p < 0.001; political LR = 16.4 (ΔAIC +6.4), but NGA-Wald p = 0.094.
  - NGA fixed effects (change over time within the same region): information LR = 48.8 (p < 0.001, ΔAIC +44.8); political LR = 7.1 (p = 0.22, ΔAIC −3.0).
  - Infrastructure (Infra) control: information LR = 18.2 (ΔAIC +14.2); political LR = 11.7 (p = 0.039, ΔAIC +1.7). The result does not change.
- **Preregistered decision:** The information block makes a robust contribution; the political block narrowly fails the ΔAIC threshold (+1.6; threshold 2) → by the rule, "in favor of the thesis". The political-block side of this decision hinges on 0.4 AIC units.
- **Control not in the preregistration (added afterwards):** Seshat's Info score also counts "sacred texts" and "religious literature", which makes the result partly self-confirming. With these two variables removed and the information score rebuilt from 13 variables (n = 426):
  - information LR = 11.15 (p = 0.004, ΔAIC +7.2), NGA-Wald p = 0.034
  - political LR = 15.27 (p = 0.009, ΔAIC +5.3), NGA-Wald p = 0.032
  - **Both pass the rule and are robust.** The contributions are roughly equal: Info13 +1.28 (odds ratio ≈ 3.6), Gov +1.26 (≈ 3.5). The pure scale variables (Pop, Terr, Cap) are again not significant.

## 3. Limitations
1. **No causation.** Cross-sectional (SCCS) and observational time-series (Seshat) data; this analysis does not test which came first.
2. **Diffusion.** Writing, money and moralizing gods have often spread together in the same package (world religions, imperial culture). Most of the effect in SCCS is this.
3. **Measurement.** EA034/SCCS238 rewards a "high, creator, morally concerned" god of the Abrahamic type; Confucian, Buddhist or Hindu conceptions can score low (the exploratory models K1–K4 show that this bias changes the result for the political block). The book's concept of "generalization" differs from this.
4. **Seshat coding.** The distinction between "unknown" and "absent" is contested (Whitehouse et al. 2019 retracted; Beheim et al. 2021). The information score includes religious texts (controlled above). The explanatory variables come from the authors' single-imputation table; multiple-imputation uncertainty was not taken into account.
5. **Multicollinearity.** In Seshat the blocks correlate at around 0.8; which variable counts as "information" and which as "political" can affect the result (for example Gov, i.e. bureaucracy and written law, in fact lies at the intersection of the two blocks).
6. **Controls not in the preregistration were added afterwards.** They are explicitly labeled as such (see Section 5, Deviations). Their direction was to weaken the thesis.
7. **The Ethnographic Atlas** (1,291 societies) could not be used because it contains no information variable. Pulotu was not tried.
8. **Construct validity.** The dependent variables measure moralism, not unification or generality; Seshat MSP also covers impersonal punishment. The fourfold coding required for C5 is absent.
9. **The real form of Galton's problem is horizontal diffusion** (world religions cross language families). Clustering by language family does not capture this; spatial-autocorrelation and phylogenetic methods were not used.

## 4. Exploratory models (not preregistered; added after the review round)
None of these models was in the preregistration, and they do not enter the decision rule. The aim is to see how sensitive the main result is to model specification and to the Abrahamic bias of the measure. Code: `analysis.py`, section "EXPLORATORY"; numbers: `results.json` → `EXPLORATORY`. Some of the binary models carry a convergence warning (sparse cells); those rows are indicative only.

**Descriptive (SCCS):** Share with a moralizing high god by hierarchy code: code 1 (no supralocal level) 8% (74 societies), code 2 30% (43), code 3 35% (20), code 4 61% (18), code 5 17% (12). The relation has an inverted-U shape. EA034 scores of the 12 societies at code 5: Chinese 1, Japanese 2, Annamese 1, Thai 2, Ancient Khmer 2, Javanese 1, Ancient Romans 1, Inca 2, Kafa 2, Uttar Pradesh 2, Russians 4, Punjabi 4.

| Model (SCCS, macro-area fixed effects) | Information block remaining: LR (df), p, ΔAIC | Political block remaining: LR (df), p, ΔAIC |
|---|---|---|
| Main model, ordinal (preregistered; for comparison) | 11.24 (2), 0.004, +7.2 | 0.71 (2), 0.70, −3.3 |
| K1 Hierarchy categorical, ordinal | 11.09 (2), 0.004, +7.1 | **17.11 (5), 0.004, +7.1** |
| K1 Hierarchy categorical, binary (convergence warning) | 23.15 (2), < 0.001, +19.2 | 14.09 (5), 0.015, +4.1 |
| K1b Categorical + world religion, ordinal | 4.31 (2), 0.12, +0.3 | **23.01 (5), < 0.001, +13.0** |
| K2 Hierarchy quadratic, ordinal | 12.15 (2), 0.002, +8.2 | **16.73 (3), < 0.001, +10.7** |
| K2 Hierarchy quadratic, binary (convergence warning) | 24.06 (2), < 0.001, +20.1 | 12.18 (3), 0.007, +6.2 |
| K3 Code-5 societies excluded (n = 155), ordinal | 10.35 (2), 0.006, +6.4 | 3.99 (2), 0.14, −0.0 |
| K3 Code 5 excluded, binary (convergence warning) | 19.73 (2), < 0.001, +15.7 | 0.86 (2), 0.65, −3.1 |
| K4 East/SE Asia indicator, linear, ordinal | 13.31 (2), 0.001, +9.3 | 0.57 (2), 0.75, −3.4 |
| K4 East/SE Asia indicator, categorical, ordinal | 13.29 (2), 0.001, +9.3 | 10.44 (5), 0.064, +0.4 |

The East/Southeast Asia indicator was built from D-PLACE regions (China, Eastern Asia, Indo-China, Malesia; 21 societies). 5% of these societies have a moralizing high god, against 26% of the others.

| Model (Seshat, binary, region and time controls) | Information block remaining | Political block remaining |
|---|---|---|
| Main model (preregistered) | 19.18 (2), < 0.001, +15.2 | 11.62 (5), 0.040, +1.6 |
| S1 Hier quadratic | 21.04 (2), < 0.001, +17.0 | **19.41 (6), 0.004, +7.4** |
| S2 East and Southeast Asia records excluded (n = 356) | 16.41 (2), < 0.001, +12.4 | 10.84 (5), 0.055, +0.8 |
| S3 Wald clustered by language family, main model (preregistered) | W = 12.06 (2), p = 0.002 | **W = 17.46 (5), p = 0.004** |
| S3 Wald clustered by language family, information score without sacred texts | W = 4.86 (2), p = 0.088 | W = 11.12 (5), p = 0.049 |

In Seshat the region fixed effect already contains the EastAsia and SoutheastAsia categories, so adding a separate indicator would not change the model; for the sensitivity check the records of these two regions were therefore excluded (S2).

**Rough model comparison (not a Bayes factor):** The value of exp(ΔAIC/2) for adding the information block is ≈ 37 in the SCCS ordinal main model and ≈ 2000 in Seshat; the more heavily penalized exp(ΔBIC/2) is ≈ 1.7 in SCCS and ≈ 34 in Seshat. The maximum likelihood ratio and the AIC difference are not Bayes factors; the Kass–Raftery scale does not apply to them.

**What the exploratory models show:**
- The political block's "making no contribution" in SCCS depends on hierarchy being entered linearly. Entered as categorical or quadratic, the political block also passes the rule; this effect comes largely from the low EA034 scores of the largest states (code 5): when the code-5 societies are excluded, or the East/Southeast Asia indicator is added, the political block falls below the threshold again. So the result "political centralization does not explain it" depends on Confucian, Buddhist and Roman conceptions scoring low on a measure that rewards the Abrahamic type.
- With hierarchy entered as categorical and world religion controlled (K1b), the information block is below the threshold, while the political block is clearly significant. That is, the "winning" block changes as the model specification changes.
- In Seshat too, with Hier entered as quadratic, the political block passes the rule; it is also robust under the preregistered language-family clustering.
- Conclusion: with these measures, these data cannot distinguish the information-integration explanation from the political-centralization explanation.

**Coding note (SCCS).** The data code the Babylonians as "no high god" (EA034 = 1), and the deeply Islamized Javanese as 1 as well; the Hebrews, meanwhile, score 4 on EA034 but count as a local religion in the world-religion variable (SCCS2002). These measures are coarse for historical societies.

## 5. Deviations (from the preregistration)
`preregistration.md` was not changed; all deviations from the preregistration are listed here.
1. **Cluster bootstrap instead of a cluster-robust Wald test for the SCCS ordinal model.** The preregistration called for a block Wald test with cluster-robust errors by language family in SCCS. Because statsmodels' ordinal model does not provide a cluster-robust covariance, a cluster bootstrap at the language-family level (300 replicates) was used for the ordinal model; for the binary model the Wald test was done as preregistered.
2. **The clustering level in the definition of "robust" was ambiguous.** For Seshat the preregistration listed both NGA and language-family clustering but did not say which the decision would rest on. In the first report the decision was based on the NGA level; the result at the language-family level (political block also robust, p = 0.004) was not made sufficiently visible in that report's summary. It is now reported explicitly.
3. **Two controls not in the preregistration (added in the first report):** the world-religion control in SCCS (E1) and the information score without sacred texts in Seshat (E2). That Seshat's Info score includes sacred texts could have been seen in advance from the codebook; it was not put in the preregistration.
4. **Exploratory models added after the review round:** K1–K4 (SCCS) and S1–S3 (Seshat), Section 4 above. They do not enter the decision rule.
5. **Seshat Infra control:** It was in the preregistration as a robustness check; it was done by dropping rows with missing values (n was not specified in the preregistration).
6. **Post-hoc interpretation.** The reading "writing together with an administrative apparatus" was not in the preregistration; it emerged after the Gov coefficient in Seshat had been seen. It is not a finding but a hypothesis that must be tested with new data (e.g. Pulotu or a newer Seshat release) and a preregistration deposited with an independent registry.
7. **The preregistration was not deposited with an independent registry.** `preregistration.md`, `analysis.py` and the first results text were written in the same working folder, a few minutes apart; the timestamp is the author's own declaration.
8. **Figure:** Besides the main model and the controls outside the preregistration, the figure also shows the categorical-hierarchy model for SCCS and the preregistered Wald test clustered by language family for Seshat; the vertical axis is therefore "χ² test statistic (LR or Wald)".

## 6. Text in the book
The summary in the book (Chapter 11, "An exploratory test with a proxy variable") follows the verdict in this file. Phrases that overstate the result, such as "the first result came out in my favor" or "more robust", are not used.
