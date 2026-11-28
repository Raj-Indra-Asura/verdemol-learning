# Week 01 closed-book quiz: molecule text and IDs

Close the notes first. Pass is **8/10**. Write your score only after checking the key.

## Questions

1. What does SMILES represent?
2. Why can `CCO` and `OCC` describe the same molecule?
3. What is parsing, and what should happen when a SMILES string is invalid?
4. What is canonical SMILES intended to make repeatable?
5. What does the Week 01 `Uncharger` do, and what should the program record about charge?
6. What does a dot between SMILES fragments tell you? What does our tool do with those fragments?
7. Why keep both the input string and cleaned string?
8. What is an InChIKey useful for, and what does a matching key not prove?
9. Why report duplicate rows rather than overwrite or delete them?
10. Why can the ten-row practice CSV not be used to measure a model's accuracy?

## Answer key

1. A text notation for atoms and bonds in a molecule. See [A molecule can be written as text](learning-notes.md#a-molecule-can-be-written-as-text).
2. The atom order differs, but the atom connections are the same. Canonicalization chooses a consistent spelling.
3. Parsing checks the text and builds a molecule the program can inspect. Invalid text must raise a clear error; it must not be used to create an ID.
4. It makes different valid spellings of the same parsed structure produce a repeatable text form under the chosen rules.
5. It neutralizes charges it can safely change. Record total formal charge before and after; do not claim every charged species becomes neutral.
6. A dot marks disconnected pieces. Count them, mark the row as a mixture when there is more than one, and keep every piece.
7. So a reader can compare what came in with the transformation that was applied.
8. It identifies a standardized structure for matching records. It does not prove equal measurements, source, biological effect, or that all chemically related structures should be merged.
9. Repeated molecule rows can have different names, measurements or origins. Keeping them lets a later, task-aware step make an explicit decision.
10. It contains molecule examples but no measured outcome labels, so there is no true answer to compare with a model prediction.

---

**Previous:** [Checklist](validation-checklist.md) · **Next:** [Reflection](reflection.md) · [Contents](../../LEARNING_PATH.md)
