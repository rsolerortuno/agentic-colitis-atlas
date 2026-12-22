# Independent human evaluator pack (Phase 1 -> Phase 2)

This file holds the outreach templates, calibration outline, and availability registry prepared for the author. No external invitations are sent automatically.

## Selection criteria

- **Profile:** Biomedical or bioinformatics experience with critical reading of omics, genetics, or translational evidence.
- **Independence:** No involvement in building, prompting, reviewing, or editing the ulcerative colitis atlas.
- **Targets:** 2 primary independent evaluators, 2 backups, and 1 human adjudicator (only if needed to resolve post-consensus disagreements).
- **Pre-sharing checks:** Agree on confidentiality, any conflicts of interest, expected time commitment, and recognition (acknowledgment by name vs co-authorship if ICMJE criteria are met) before sharing private drafts.

## Invitation template (Spanish)

> Estoy estudiando si un verificador automático mejora la fidelidad de informes científicos generados sobre evidencias biomédicas congeladas. Busco dos personas con experiencia en lectura crítica de resultados biomédicos o bioinformática, ajenas al desarrollo del atlas, que contrasten de forma independiente frases breves con sus registros de evidencia citados, sin conocer qué condición del sistema generó cada frase. Vuestras anotaciones formarán la referencia humana del artículo.
>
> Propongo empezar con una calibración breve de 10 ejemplos para alinear la rúbrica y, tras medir el tiempo real que lleva, acordar juntos el tamaño del lote y la dedicación. Antes de compartir material acordaremos confidencialidad, posibles conflictos de interés y la forma de reconocimiento (por nombre en agradecimientos o según contribución). ¿Te interesaría participar y tendrías disponibilidad en las próximas semanas?

## Invitation template (English)

> I am evaluating whether a deterministic verifier improves the factual fidelity of biomedical synthesis reports generated from frozen evidence records. I am looking for two independent readers with biomedical or bioinformatics experience, uninvolved in building the atlas, to judge short claims against their cited evidence records while blinded to the system condition and automated checks. Your annotations will serve as the human reference standard for the paper.
>
> I propose starting with a short 10-example calibration exercise to align the rubric and measure annotation time, then agreeing together on a manageable batch size and schedule. Before sharing any material we will confirm confidentiality, potential conflicts of interest, and credit (named acknowledgment or contribution-based credit). Would you be interested and available over the next few weeks?

## Calibration outline (before opening the blind test set)

1. Use 10 external calibration examples (never drawn from the final blind test set and excluding the 6 historical cases from `evals/claim_check.json`).
2. Align rules on:
   - Splitting statements into atomic claims.
   - Assigning labels: `supported`, `contradicted`, `not_in_evidence` (insufficient), `not_evaluable`.
   - Handling statements whose citation list was modified or stripped by the filter.
3. Measure pre-consensus inter-rater agreement and minutes per 10 claims before fixing the test batch size.
4. Freeze `evals/protocol.md` and the rubric before generating or unblinding the final test set.

## Availability & conflict registry (author-maintained)

| Role | Initials / ID | Background | Independent of atlas? | COI & confidentiality confirmed? | Credit agreed? | Availability | Status |
|---|---|---|---|---|---|---|---|
| Evaluator 1 | TBD | — | — | No | No | — | Pending author outreach |
| Evaluator 2 | TBD | — | — | No | No | — | Pending author outreach |
| Backup 1 | TBD | — | — | No | No | — | Pending author outreach |
| Backup 2 | TBD | — | — | No | No | — | Pending author outreach |
| Human adjudicator | TBD | — | — | No | No | — | Pending author outreach |
