# Architecture & Scientific Decision Log
*(Agents: Record durable technical/scientific choices here so another AI never undoes them.)*

## Decision 1: Universal Multi-AI Relay Protocol
- Works permanently across OpenAI Codex, Google Antigravity, GitHub Copilot, Cursor, and Claude Code via `AGENTS.md` + pointer files (`GEMINI.md`, `CLAUDE.md`).
- Auto-checkpoints `HANDOFF.md` and `CHANGELOG.md` after every step to protect against sudden quota limits.

## Decision 2: Raw Data Ignored by AI, Processed by Python
- `data_raw/` is ignored in `.antigravityignore` and `.gitignore` to save tokens and keep GitHub clean.

## Decision 3: Strict Proper-Motion & Falsification Gate
- Coordinates must be propagated to AstroSat observation epochs and verified against shifted-sky chance trials + SIMBAD before reporting any match.
