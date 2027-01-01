# Data sources and licenses

The raw data are third-party files and are **not** included here. `./fetch_data.sh` downloads them into `analysis/data/` from the original public repositories, pinned to the exact commits that were analyzed, and verifies their SHA-256 checksums. The files were first downloaded on 2026-12-28. Only derived statistics appear in `results.json`, `results.md` and the book.

## 1. Seshat Global History Databank — Equinox-2020
- Local file: `data/seshat_equinox_2022.xlsx` (GitHub file "Equinox_on_GitHub_June9_2022.xlsx")
- Download URL: https://raw.githubusercontent.com/seshatdb/Equinox_Data/602c7cdf0649e1fbbdb37f5b5a387edbe19915d0/Equinox_on_GitHub_June9_2022.xlsx
- Repository: https://github.com/seshatdb/Equinox_Data — DOI: https://doi.org/10.5281/zenodo.6642229
- License: CC BY-NC-SA, as stated in the repository description and README ("open for free use under a Creative Commons Attribution Non-Commercial (CC By-NC SA) license. By downloading the data files you agree to abide by the terms of CC-By-NC SA"). Note that the repository's `LICENSE` file contains the CC0 1.0 text; the stricter stated terms (attribution, non-commercial, share-alike) are followed here. Raw data are not redistributed.
- Sheets used: AggrSCWarAgriRelig (MSP), ImpSCDat (Pop, Terr, Cap, Hier, Gov, Info, Money — the single-imputation table the authors recommend for use as explanatory variables), TSDat123 (detailed variables for the information score without religious texts), Polities (world region, language family).
- Context: The study by Whitehouse et al. (2019, Nature 568:226–229), done with an earlier version of these data, was retracted in 2021. Beheim et al. (2021, Nature 595:E29–E34) showed that its result depended on treating "unknown" values as "absent". This analysis does not ask that study's question (do moralizing gods come before or after complexity?) but which component of complexity goes together with MSP; the coding problem nonetheless applies as a limitation.

## 2. Standard Cross-Cultural Sample (SCCS) — D-PLACE release
- Local files: `data/sccs_data.csv`, `sccs_societies.csv`, `sccs_codes.csv`, `sccs_variables.csv`
- Download URLs (release v3.4, commit 6857ed6):
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-sccs/6857ed61d7ed6cb91ac03622a5086b97e7df6ae5/cldf/data.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-sccs/6857ed61d7ed6cb91ac03622a5086b97e7df6ae5/cldf/societies.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-sccs/6857ed61d7ed6cb91ac03622a5086b97e7df6ae5/cldf/codes.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-sccs/6857ed61d7ed6cb91ac03622a5086b97e7df6ae5/cldf/variables.csv
- Repository: https://github.com/D-PLACE/dplace-dataset-sccs (CLDF)
- License: CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/)
- Original sources: Murdock & White 1969 (the sample); SCCS238 = Ethnographic Atlas EA034 "high gods" (Swanson 1960 definition); SCCS149/155 Murdock & Provost 1973 cultural complexity scales; SCCS237 Murdock 1967; SCCS1122 population; SCCS2002 world religions (Rosenblatt, Walsh & Jackson 2011).

## 3. Ethnographic Atlas — D-PLACE release (downloaded, not used in the main test)
- Local files: `data/ea_data.csv`, `ea_societies.csv`, `ea_codes.csv`, `ea_variables.csv`
- Download URLs (commit ec0d0b8):
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-ea/ec0d0b8b40c6ef1e85e5f0d4de24a34cd2375599/cldf/data.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-ea/ec0d0b8b40c6ef1e85e5f0d4de24a34cd2375599/cldf/societies.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-ea/ec0d0b8b40c6ef1e85e5f0d4de24a34cd2375599/cldf/codes.csv
  - https://raw.githubusercontent.com/D-PLACE/dplace-dataset-ea/ec0d0b8b40c6ef1e85e5f0d4de24a34cd2375599/cldf/variables.csv
- Repository: https://github.com/D-PLACE/dplace-dataset-ea — License: CC BY-NC 4.0
- It contains 1,291 societies but no information variables such as writing or money, so it cannot compare the two blocks. `analysis.py` does not read these files; they are fetched only for completeness.

## 4. Glottolog (language families and macro-areas)
- Local file: `data/glottolog_languages.csv`
- Download URL (release v5.4, commit 84977fc): https://raw.githubusercontent.com/glottolog/glottolog-cldf/84977fcab99ddca540550ba99984a32e908a7fcf/cldf/languages.csv
- Repository: https://github.com/glottolog/glottolog-cldf — License: CC BY 4.0
