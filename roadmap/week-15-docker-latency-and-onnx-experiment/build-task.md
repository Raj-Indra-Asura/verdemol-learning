# Week 15 build task: Docker, Latency Profiling & ONNX Experiment

*Specification skeleton. No production solution or completed result is claimed here.*

- **Target:** `deployment/Dockerfile`
- **Bring:** 14 service, test inputs and expected responses.
- **Scope:** Multi-stage Dockerfile (<15s boot), p95 < 250 ms CPU latency profiling, PyTorch CPU vs. ONNX experiment (chemprop#1335)
- **Hand on:** A reproducible container and benchmark with machine, batch size, warm-up, boot time and p95 latency. Compare native results with the optional export; keep the working native path if export fails. Record measurements, not promises.

## Instructions to write
For each step in the separate `verdemol` repo, specify the working folder, input and shape, action, output and failure case. Give the check, expected observation and a link to the part of the notes that teaches it.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
