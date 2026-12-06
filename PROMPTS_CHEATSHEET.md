# Copy-Paste Prompts Cheat Sheet (Codex <-> Google Antigravity)

## Prompt 1 — First Start in Codex (Project 1, Phase 1)
*(Use GPT-6 Luna, Standard speed, Medium effort)*

```text
RESUME — Read AGENTS.md, PROJECT_GOAL.md, HANDOFF.md, DECISIONS.md, and .agents/context/personal-mission.md (keep personal details strictly private).
My .venv is already installed via setup_env.bat.

Skip waiting for approval and execute Phase 1 right now:
1. Write `src/01_fetch_gaia_bh.py` to query ESA Gaia DR4 TAP (or locate the exact public DR4 black hole / candidate table) and save (source_id, ra, dec, pmra, pmdec, parallax) to `data_raw/gaia_dr4_bh_candidates.csv`.
2. Run it using `.venv\Scripts\python.exe` and print ONLY row count, column names, and first 5 rows.
3. Immediately update `HANDOFF.md` and append to `CHANGELOG.md` (including any failed queries or dead ends).

Keep your chat reply under 5 lines.
```

## Prompt 2 — Resume in Google Antigravity (or Switch Back to Codex)
*(Open the exact same project folder and paste this)*

```text
RESUME — Follow the RESUME protocol in AGENTS.md. Read HANDOFF.md, DECISIONS.md, top 2 entries of CHANGELOG.md, PROJECT_GOAL.md, and .agents/context/personal-mission.md (keep personal details strictly private). Check `git log -n 5 --stat` if Git exists.

Reply in 4 short bullets: what is done, dead ends to avoid, and the exact next step in HANDOFF.md. Wait for my "Go" before running scripts.
```

## Prompt 3 — Handoff Before Switching AI (When Quota Gets Low)

```text
HANDOFF — Follow the HANDOFF protocol in AGENTS.md right now. Overwrite HANDOFF.md, append all changes and dead ends to CHANGELOG.md, commit safe files to Git if available, and confirm in 1 line.
```
