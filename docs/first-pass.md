# First-pass evaluation protocol

Use a fresh run ID. Capture at the producer boundary, before any command that reads, edits or verifies the output. Save the actual task instructions, versioned agent definition and the exact evidence shown, including tool responses, under the ignored .drafts directory. A list of IDs alone cannot substitute for the evidence. Keep these records private.

```bash
python scripts/capture_draft.py runs/EXAMPLE expression --stage specialist --model MODEL_VERSION --prompt runs/EXAMPLE/.drafts/task.txt --prompt .claude/agents/agente-expresion.md --evidence runs/EXAMPLE/.drafts/evidence.json --file runs/EXAMPLE/agent_expression.json
```

Replace placeholders with actual values. Repeat for each specialist, using a distinct task ID. For the complete initial narrative use task summary, stage narrative, the orchestration prompt, its own frozen inputs and narrative.json. Record before coverage or review. Pass --attempt 2 for the next version. Replace --file PATH with --failure timeout, provider, interrupted or missing when no file was produced. Record an empty file as-is. The script refuses overwrites and missing predecessors. A hash chain is a consistency check, not protection against deletion.

For eligibility compare the raw bytes to independent producer logs, match every expected task including failures, inspect timestamps and check the prompt and evidence digests. If a client repairs output internally or the record starts after a correction, exclude it from the paired study. A test of this archive alone cannot establish that real first drafts are complete. No historical run is relabelled.
