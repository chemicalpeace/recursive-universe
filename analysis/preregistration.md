> Translated from the original preregistration text dated 28 December 2026; not deposited in an independent registry.

# Preregistration: Generalization of the god concept — information integration or political centralization?

Written: 2026-12-28, before the analysis code was run and before any relationship between the dependent variable and the explanatory variables was looked at. (At this stage only the structure of the data files, the variable codes and the number of non-missing observations were examined.)

## Claim under test (C5 in the book)
As societies grow and information becomes integrated, conceptions of god generalize (from local, amoral spirits to universal gods concerned with morality).

## Hypotheses
- **H1 (information block, the thesis itself):** With the political block controlled, the information block (writing/records, money) makes a significant additional contribution to predicting a generalized/moralizing conception of god; the coefficients are positive.
- **H2 (political block, rival hypothesis):** With the information block controlled, the political block (supralocal administrative hierarchy, population/scale, administrative apparatus) makes a significant additional contribution; the coefficients are positive.
- H1 and H2 are not mutually exclusive; both may be true, or both false.

## Datasets
1. **SCCS (Standard Cross-Cultural Sample, 186 societies), open D-PLACE release** (github.com/D-PLACE/dplace-dataset-sccs, CC BY-NC 4.0).
   - Dependent: SCCS238 "Religion: high gods" (= EA034): 1 absent, 2 present but not active in human affairs (otiose), 3 active but not concerned with morality, 4 active and concerned with morality. The main model is a 4-category ordinal model; the secondary model is binary (4 = moralizing high god, 1–3 = not).
   - Political block: SCCS237 jurisdictional hierarchy beyond the local community (1–5), SCCS1122 total population, log10 class (1–8).
   - Information block: SCCS149 writing and records (1–5), SCCS155 money (1–5).
   - Control: Glottolog macro-area (fixed effect).
2. **Seshat Global History Databank, Equinox-2020 release** (github.com/seshatdb/Equinox_Data, June 2022 file; CC BY-NC-SA).
   - Unit: NGA (natural geographic area) × polity record; only unique rows (uniq = y) and non-duplicates (Dupl = n), with MSP non-missing.
   - Dependent: MSP (composite score of moralizing supernatural punishment, 0–1). Main model binary: MSP ≥ 0.5. Robustness: linear model on continuous MSP.
   - Political block: Pop, Terr, Cap (log scale), Hier (hierarchy levels), Gov (administrative apparatus) — from the authors' single-imputation explanatory table ImpSCDat.
   - Information block: Info (writing, records, types of literature), Money (forms of money) — from the same table.
   - Controls: world-region fixed effect, time (millennia, linear).
   - Infra (roads, ports, markets) is put in neither block; it is added as a control in robustness checks.

## Model and tests
- SCCS: ordinal logistic (statsmodels OrderedModel) and binary logistic. Seshat: binary logistic.
- Four models in each dataset: M0 (controls only), M_S (controls + political), M_B (controls + information), M_SB (all).
- **Remaining contribution of the information block:** likelihood-ratio (LR) test M_S → M_SB, and ΔAIC. **Remaining contribution of the political block:** LR test M_B → M_SB, and ΔAIC.
- In addition, standardized coefficients and correlations/VIF among the explanatory variables are reported (as a multicollinearity warning).

## Galton's problem (clustering)
- SCCS: block Wald tests with cluster-robust standard errors by language family (Glottolog).
- Seshat: cluster-robust Wald tests by NGA; also by language family. Additional robustness: linear model with NGA fixed effects (change over time within the same region).

## Decision rule (set in advance)
- A block counts as "making a remaining contribution" ⇔ LR test p < 0.05 **and** ΔAIC ≥ 2 (in favor of adding it) **and** the sum of the block's coefficients is positive.
- It counts as "robust" ⇔ in addition, the cluster-robust block Wald test gives p < 0.05.
- Outcome table:
  - Only the information block makes a robust contribution → in favor of the thesis.
  - Only the political block makes a robust contribution → against the thesis, in favor of the rival.
  - Both → both leave an independent trace; the "information" emphasis of C5 is not sufficient on its own and must be stated together with political scale.
  - Neither (but jointly significant) → the data cannot separate the two explanations (the blocks are entangled).
- If the two datasets give different results, both are reported; neither is chosen while the other is hidden.

## Known limitations (stated in advance)
- Cross-sectional data do not show causation. Writing and money have often spread together with world religions (diffusion).
- The distinction between "unknown" and "absent" in Seshat's MSP is contested (Whitehouse et al. 2019, Nature, retracted in 2021; the reanalysis by Beheim et al. 2021 showed this coding problem).
- The Ethnographic Atlas (1,291 societies) was not included in the main test because it contains no information-block variable.
