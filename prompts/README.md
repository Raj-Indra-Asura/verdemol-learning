# Prompts to write the book, one piece at a time

Use these in a model that can read this learning repository. **Copy one line** into a new chat. Each phase starter writes only its first overview, not four weeks at once. The shared [author contract](phase_author_prompt.md) defines the files, teaching rules and stop conditions.

| Phase | Copy this to start | Before leaving the phase, review that the book teaches how to… |
|---|---|---|
| 1 · Weeks 01–04 | `Follow prompts/phase_author_prompt.md. Phase 1, Week 01, section overview. Stop after that section.` | Go from molecule text to checked data, separate groups and a repeatable first score. |
| 2 · Weeks 05–08 | `Follow prompts/phase_author_prompt.md. Phase 2, Week 05, section overview. Stop after that section.` | Compare trees and graph models on the same rows; join predictions that were made without seeing each row in training. |
| 3 · Weeks 09–12 | `Follow prompts/phase_author_prompt.md. Phase 3, Week 09, section overview. Stop after that section.` | Show uncertainty, refuse unsupported predictions, explain mistakes and replay the frozen Week 11 bundle without new work in Week 12. |
| 4 · Weeks 13–16 | `Follow prompts/phase_author_prompt.md. Phase 4, Week 13, section overview. Stop after that section.` | Carry the same result and warning from batch scoring to the command line, web service and demo; check what may be shared. |
| 5 · Weeks 17–20 | `Follow prompts/phase_author_prompt.md. Phase 5, Week 17, section overview. Stop after that section.` | Install a clean package, respect human-only upstream work, trace report claims to evidence and hand over the project. |

**Then pick one job.** For example, these are the next calls for Week 01. Change `01` to any week from `01` to `20`. The week number selects the folder; do not guess its spelling.

```text
Follow prompts/phase_author_prompt.md. Week 01, section notes only.
Follow prompts/phase_author_prompt.md. Week 01, section practice only.
Follow prompts/phase_author_prompt.md. Week 01, section lab only.
Follow prompts/phase_author_prompt.md. Week 01, section answers only.
Follow prompts/phase_author_prompt.md. Week 01, section build only.
Follow prompts/phase_author_prompt.md. Week 01, section checks only.
Follow prompts/phase_author_prompt.md. Week 01, section reference only.
Follow prompts/phase_author_prompt.md. Week 01, section quiz only.
Follow prompts/phase_author_prompt.md. Week 01, section reflection only.
Follow prompts/adversarial_reviewer_prompt.md. Review Week 01 only. Do not edit.
```

For a long lesson, narrow the request: `Follow prompts/phase_author_prompt.md. Week 01, section notes: first-time setup only. Preserve the rest.` Continue with the next named heading, including in a fresh chat. If an entire week fits the model's budget, use `Follow prompts/phase_author_prompt.md. Author Week 02 only, from overview through reflection. Stop before the next week.` Use the same review afterward.

**Advance on evidence, not on file count.** Fix the specific section named by the review and review again. After accepting the evidence, the human editor changes the author-review line in that week's overview to `accepted` with a date and a reference to the review. A new chat can read it there. Then start the next week with `Follow prompts/phase_author_prompt.md. Week 02, section overview only.` At Weeks 04, 08, 12, 16 and 20 also use `Follow prompts/adversarial_reviewer_prompt.md. Review the Phase 1 handoff only. Do not edit.` Change the phase number. The [progress tracker](../progress-tracker.md) belongs to the learner, not the author.
