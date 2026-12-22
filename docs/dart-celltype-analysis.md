# DART-Inspired Cell-Type Directionality & Compartment Fidelity Analysis

- **Generated (UTC):** `2026-12-22T18:37:17.981569+00:00`
- **Genes scored (`expression_meta` ∩ `sc_summary`):** `17,111`
- **Retrospective approved-UC MoA directional concordance:** `17/17` (100.0%)
- **2026-11-28 target rationale compartment fidelity:** `10/13` (76.9%)
- **Scope limit:** Retrospective computational hypothesis score combining bulk meta-DE, composition adjustment, single-cell attribution, and human safety annotations. Does not measure pharmacological perturbation in vitro or in patients.

## 1. Retrospective Anchor on Approved UC Therapies

| Gene | Known MoA | Disease dir | Meta log2FC | Dominant compartment | Share | Off-target alerts | DART score | Concordant |
|---|---|---|---:|---|---:|---|---:|---|
| `ALOX5` | inhibitor | up | +1.22 | myeloid | 55% | none | 0.386 | YES |
| `IL12B` | inhibitor | missing | — | — | — | — | — | n/a |
| `IL23A` | inhibitor | up | +1.28 | lymphoid | 46% | broad_non_target_expression(54%) | 0.259 | YES |
| `ITGA4` | inhibitor | up | +0.75 | lymphoid | 56% | none | 0.307 | YES |
| `ITGB7` | inhibitor | up | +0.38 | lymphoid | 50% | broad_non_target_expression(50%) | 0.074 | YES |
| `JAK1` | inhibitor | up | +0.40 | lymphoid | 47% | genetic_constraint_loeuf, mendelian_lof_phenotype, broad_non_target_expression(53%) | 0.000 | YES |
| `JAK2` | inhibitor | up | +0.83 | myeloid | 37% | mendelian_lof_phenotype, known_safety_events(2), broad_non_target_expression(63%) | 0.000 | YES |
| `JAK3` | inhibitor | up | +1.61 | lymphoid | 66% | mendelian_lof_phenotype | 0.232 | YES |
| `MC2R` | agonist | missing | — | — | — | — | — | n/a |
| `NR3C1` | agonist | down | -0.04 | lymphoid | 60% | genetic_constraint_loeuf, mendelian_lof_phenotype, known_safety_events(10) | 0.000 | YES |
| `PPARG` | agonist | down | -1.29 | epithelial | 83% | mendelian_lof_phenotype, known_safety_events(10) | 0.100 | YES |
| `PPAT` | inhibitor | up | +0.27 | lymphoid | 32% | broad_non_target_expression(68%) | 0.202 | YES |
| `PTGS1` | inhibitor | up | +0.31 | stromal | 44% | known_safety_events(9), broad_non_target_expression(56%) | 0.000 | YES |
| `PTGS2` | inhibitor | up | +2.35 | myeloid | 78% | genetic_constraint_loeuf, known_safety_events(10) | 0.174 | YES |
| `S1PR1` | modulator_inhibitor | up | +1.22 | lymphoid | 48% | genetic_constraint_loeuf, broad_non_target_expression(52%) | 0.000 | YES |
| `S1PR4` | modulator_inhibitor | up | +0.66 | lymphoid | 73% | none | 0.344 | YES |
| `S1PR5` | modulator_inhibitor | up | +0.78 | lymphoid | 96% | none | 0.455 | YES |
| `TNF` | inhibitor | up | +0.91 | lymphoid | 69% | known_safety_events(8) | 0.164 | YES |
| `TYK2` | inhibitor | up | +0.35 | lymphoid | 30% | mendelian_lof_phenotype, broad_non_target_expression(70%) | 0.000 | YES |

## 2. 2026-11-28 Nominated Targets — DART Directionality & Off-Target Profile

| List | Gene | Disease dir | Expected MoA | Dominant compartment | Share | Retained frac | Off-target alerts | DART score |
|---|---|---|---|---|---:|---:|---|---:|
| `first_in_class` | `SDR16C5` | up | inhibitor | epithelial | 92% | 66% | none | 0.639 |
| `first_in_class` | `CYP4X1` | up | inhibitor | epithelial | 89% | 52% | none | 0.606 |
| `first_in_class` | `CPXM1` | up | inhibitor | stromal | 87% | 41% | none | 0.662 |
| `first_in_class` | `CHRDL2` | up | inhibitor | stromal | 94% | 28% | none | 0.703 |
| `known` | `SERPINB5` | up | inhibitor | epithelial | 95% | 68% | none | 0.904 |
| `known` | `CXCL1` | up | inhibitor | stromal | 58% | 13% | none | 0.638 |
| `known` | `CHI3L1` | up | inhibitor | stromal | 94% | 37% | none | 0.821 |
| `known` | `REG1B` | up | inhibitor | epithelial | 88% | 56% | none | 0.845 |
| `repurposing` | `INHBA` | up | inhibitor | stromal | 50% | 31% | genetic_constraint_loeuf | 0.352 |
| `repurposing` | `CFB` | up | inhibitor | epithelial | 61% | 55% | mendelian_lof_phenotype | 0.400 |
| `repurposing` | `LY96` | up | inhibitor | lymphoid | 61% | 15% | none | 0.403 |
| `repurposing` | `SELP` | up | inhibitor | stromal | 86% | 25% | known_safety_events(1) | 0.443 |
| `genetic` | `TUFM` | down | agonist | epithelial | 32% | 59% | broad_non_target_expression(68%) | 0.153 |
| `genetic` | `CEBPB` | up | inhibitor | myeloid | 30% | 19% | known_safety_events(1), broad_non_target_expression(70%) | 0.000 |
| `genetic` | `FIGNL1` | up | inhibitor | lymphoid | 38% | 114% | broad_non_target_expression(62%) | 0.260 |
| `genetic` | `CFAP90` | down | agonist | epithelial | 100% | n/a | none | 0.475 |

## 3. Compartment Fidelity Audit (`runs/2026-11-28/findings.json`)

| Gene | List | Mentioned compartments | Atlas dominant compartment | Share | Match |
|---|---|---|---|---:|---|
| `SDR16C5` | `first_in_class` | epithelial | epithelial | 92% | YES |
| `CYP4X1` | `first_in_class` | epithelial | epithelial | 89% | YES |
| `CPXM1` | `first_in_class` | epithelial, stromal | stromal | 87% | YES |
| `CHRDL2` | `first_in_class` | stromal | stromal | 94% | YES |
| `SERPINB5` | `known` | epithelial | epithelial | 95% | YES |
| `CXCL1` | `known` | myeloid | stromal | 58% | NO |
| `CHI3L1` | `known` | epithelial | stromal | 94% | NO |
| `REG1B` | `known` | epithelial | epithelial | 88% | YES |
| `CFB` | `repurposing` | epithelial | epithelial | 61% | YES |
| `SELP` | `repurposing` | endothelial | stromal | 86% | NO |
| `TUFM` | `genetic` | epithelial | epithelial | 32% | YES |
| `CEBPB` | `genetic` | myeloid | myeloid | 30% | YES |
| `CFAP90` | `genetic` | epithelial | epithelial | 100% | YES |
