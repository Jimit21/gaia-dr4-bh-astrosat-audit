# Universal Multi-AI Relay Rules (Codex / Antigravity / Copilot / Claude)

## 1. Commands
- **`RESUME`**: Read `.agents/context/personal-mission.md` (PRIVATE), `PROJECT_GOAL.md`, `HANDOFF.md`, `DECISIONS.md`, top 2 entries of `CHANGELOG.md`, and run `git log -n 5 --stat` (if Git exists). Unless user says "Skip waiting", reply in <=4 bullets (Done, Dead Ends, Next Step) and wait for "Go".
- **`HANDOFF`**: Stop immediately. Overwrite `HANDOFF.md` (<=25 lines), append entry to top of `CHANGELOG.md` (`[Date] Agent | Files | Verified Output | Dead Ends | Next`), update `DECISIONS.md` if needed, commit safe files to Git (never `.agents/` or `data_raw/`), reply: `Handoff saved. Safe to switch AI.`

## 2. Auto-Checkpoint (Quota Crash Shield)
After EVERY completed subtask (script written, bug fixed, test run), immediately update `HANDOFF.md` and append 3 lines to `CHANGELOG.md` BEFORE replying.

## 3. Strict Privacy
NEVER copy anything from `.agents/context/personal-mission.md` into public files, code comments, `HANDOFF.md`, `CHANGELOG.md`, `DECISIONS.md`, `README.md`, plots, or Git commits.

## 4. Token & Scientific Rules
- Windows 11, `.venv\Scripts\python.exe`, Python 3.10+.
- NEVER read large files in `data_raw/` into chat; inspect via a 3-line Python snippet (row count, columns, first 5 rows).
- Modular, checkpointed scripts (`src/01_*.py`, `src/02_*.py`). Keep replies <=5 lines unless asked to explain.
- Zero-Hallucination Rigor: Never hype unverified matches. Always run statistical falsification & SIMBAD checks before calling anything a finding.
