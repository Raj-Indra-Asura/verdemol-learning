# Learning rules

Adapted from LeafGuard-AI's anti-copy-paste philosophy for scientific ML engineering:

1. **Build what you understand.** Learn the idea and try the example here. Then do your own build in `verdemol`. The author's reference code checks the book; it is not code for the learner to copy.
2. **Do one week at a time.** If the table is not ready, fix it before fitting a model. Do not start a later layer to work around an earlier gap.
3. **Check what you may share.** Keep raw `ApisTox` data and restricted weights out of Git. Use the [sharing rules](LICENSE_FIREWALL.md) before uploading anything.
4. **Write upstream contributions yourself.** A model may teach the process in this book. Do not use it to write patches, tests or submission text for someone else's project.
5. **Keep one learner record:** Follow the link in each reflection page to its journal. Record what you tried, the real outcome (including failures), what changed and where to find the work. Do not have a model fill this in for you.
6. **Prove the book works.** The learning repo must include a complete, AI-built [reference implementation](reference-implementation/README.md), separate from the learner's own product. Follow the actual lessons, run the applicable checks on the [pinned full inputs](datasets/README.md), and save reproducible evidence. A download, tiny lab or passing link check is not end-to-end verification.

## What every chapter owes its reader

- **The overview is a signpost.** In a few short lines, say what you will learn, what you bring from before, and what you will give to the next chapter. Put commands, long lists and technical details in the notes or build task.
- **The notes are the lesson.** Assume the reader knows only what earlier chapters taught. Introduce each new word in everyday language before using it. Spell out short names. Explain symbols, units and each column of a table. A glossary or an outside link helps with recall; neither replaces the explanation here.
- **Teach before asking.** Start with a question. Take one small example from its starting value to its result. For each new action, show *where to do it, what to do, what should happen, why, and how to recover if it does not*. Show one mistake and how to spot it. For Week 01, start with files, folders, a terminal, Python, the two repos, and opening/running a notebook. Do not assume chemistry, Git or machine learning.
- **Cover the whole build, not a word count.** Every requested operation, edge case and check must point back to a named part of the notes (or an exact earlier lesson with a short recap). Split long notes under clear headings. Add examples until a beginner could do the work without a search or a guess; do not pad short review weeks.
- **End with a handoff.** Name the result, how to check it, and who needs it next. Use the [page contract](roadmap/NAVIGATION_TEMPLATE.md). Never turn an expected result into a claim that a test passed, that a model won, or that someone published a release.
