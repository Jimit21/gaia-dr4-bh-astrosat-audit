# Which Model & Effort Level to Use (Token-Efficient Guide)

## Your Setup
- **Google Antigravity (AI Pro promo):** Gemini 4 Hydrogen (plus any non-Gemini models on separate pools if listed).
- **OpenAI Codex (Free tier):** GPT-6 Luna (Standard speed — NEVER turn on Fast mode, it burns 2x-2.5x credits).

## Phase-by-Phase Model Map
| Phase | Task | Best Tool & Model | Effort / Mode | Why |
| :--- | :--- | :--- | :--- | :--- |
| **0. Setup** | Folders, `.venv`, pip install | **No AI** (`setup_env.bat`) | 0 tokens | Never waste AI quota on setup. |
| **1. Fetch Data** | Query Gaia DR4 TAP & save CSV | **Codex (`GPT-6 Luna`)** OR **Antigravity (`Hydrogen`)** | **Low–Medium / Fast** | Straightforward API + pandas code. |
| **2. Cross-Match** | Match 111 BH coords vs AstroSat UVIT/X-ray | **Antigravity (`Hydrogen`)** | **Medium** | Needs solid `astropy` coordinate handling without overkill. |
| **3. Falsification** | Proper-motion epoch propagation, 1,000 shifted-sky trials, SIMBAD check | **Antigravity (`Hydrogen`)** | **High / Planning ON** | Hardest physics/stats part — do NOT use Low effort here. |
| **4. Plots & Handoffs** | Matplotlib charts, README, `HANDOFF.md`, bug fixes | **Codex (`GPT-6 Luna`)** OR **Antigravity (`Hydrogen`)** | **Low / Fast** | Cheap, fast, clean output. |
| **5. Email / Strategy** | Writing scientist emails, Reddit post, debugging errors | **Gemini Chat (Web/App)** | Included separately | Saves 100% of your coding-agent quota! |

## 3 Golden Quota-Saving Habits
1. Stay in ONE chat thread per phase in Codex (cached input costs ~1/10th of fresh input).
2. Keep raw data inside `data_raw/` so `.antigravityignore` blocks AI from indexing huge files.
3. Never use Fast mode in Codex or High/Planning mode for tiny formatting edits.
