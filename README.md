# sr-anytime-q16-z3-c17 (ZND-26)

**Zero-FP Fixed-Point (`Q16.16`) Shiryaev–Roberts Sequential Change-Point Detection with `Z3` Safety Proofs**

[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Paper: CC BY 4.0](https://img.shields.io/badge/Papers-CC%20BY%204.0-lightgrey.svg)](paper/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--8291--4263-A6CE39.svg)](https://orcid.org/0009-0009-8291-4263)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451746.svg)](https://doi.org/10.5281/zenodo.25451746)

Companion zero-dependency ISO C17 + Python/Z3 artifact for **ZND-26**:
- English Preprint (`CC BY 4.0`): [ZND-26_ZeroFP_Q16_Shiryaev_Roberts_Z3_EN.pdf](paper/ZND-26_ZeroFP_Q16_Shiryaev_Roberts_Z3_EN.pdf)
- Edição em Português (`CC BY 4.0`): [ZND-26_Shiryaev_Roberts_Q16_ZeroFP_Z3_PT-BR.pdf](paper/ZND-26_Shiryaev_Roberts_Q16_ZeroFP_Z3_PT-BR.pdf)

---

## Why This Artifact Exists

Continuous CI regression monitoring that re-evaluates fixed-horizon tests (e.g., one-sided $z$-tests at $\alpha = 0.05$) after every commit suffers from optional-stopping (*peeking*) collapse—inflating the $H_0$ false-alarm rate to **34.66%** over $T = 200$ steps. The **Shiryaev–Roberts (SR)** procedure guarantees $\mathbb{E}_{H_0}[\tau_{\mathrm{SR}}] \ge A$ and $\mathbb{P}_{H_0}(\tau_{\mathrm{SR}} \le T) \le T/A$ without Monte Carlo threshold calibration, but standard log-domain implementations invoke IEEE 754 `libm` (`exp`/`log1p`).

`sr_q16.h` implements log-domain SR in pure, zero-FP **`Q16.16`** integer arithmetic using a **`1,538 B`** conservative lookup table (`sr_q16_lut.h`) and ceiling-subtraction interpolation for $\psi(d) = \ln(1 + e^{-d})$.

---

## Verified Key Results (`v1.0.0`)

1. **Exhaustive 50-Digit Decimal LUT Audit (`verify_sr_z3.py`):**
   - `786,433` Q16.16 inputs $d \in [0.0, 12.0]$ verified in `1,183.9 ms`
   - **Overestimations:** `0` (`MUST be 0` to preserve $\widehat{\tau}_{\mathrm{SR}} \ge \tau_{\mathrm{SR}}^{\mathrm{exact}}$)
   - **Non-monotonic steps:** `0` | **Max step drop:** `1` (1-Lipschitz)
   - **Max underestimation:** `2.8248 LSB` (`4.3104e-5 nats`) at $d = 51197/65536$ | **Tail error ($d=12.0$):** `0.4027 LSB`
2. **Five Machine-Checked `Z3 5.5.0` SMT Proofs (`90.45 s` total):**
   - `PROOF_1_NAIVE_INT32_WRAP`: `SAT` witness (`L_prev=2145283168`, `llr=65376760` → wrapped `-2084307368`)
   - `PROOF_2_SATURATED_BOUNDS`: `UNSAT` over $2^{64}$ states
   - `PROOF_3_MONOTONICITY`: `UNSAT` over $2^{64}$ states (3/3 exhaustive sign regimes)
   - `PROOF_4_LUT_INTERP_SAFE`: `UNSAT` over $2^{32}$ unsigned states
   - `PROOF_5_GAUSS_LLR_FLOOR`: `UNSAT` over $[-2^{62}, +2^{62}]$ (exact image of `int32 × int32`)
3. **Zero-FP Static Assembly Gate (`ISA Gate v1.2 --strict`, Dual-Compiler):**
   - Dedicated Zero-FP translation unit `sr_q16_tu.c`: **`0 FP / 0 FMA / 0 DIV / 0 CHK / 0 ABI XMM / 0 EVEX`** on **both** toolchains:
     - **MSVC 19.50 (Win11):** **`9/9 PASS` (`block=0`)** — `sr_q16_step` `35 insns (124 B)` | `sr_q16_batch_api` `78 insns (292 B)`
     - **GCC 15.2.0 (Linux 7.0):** **`4/4 PASS` (`block=0`)** — `sr_q16_step_api` `35 insns (121 B)` | `sr_q16_batch_api` `79 insns (262 B)`
4. **Dual-Silicon Bare-Metal Validation (`results/win_zen2_v10.txt` + `results/linux_arrow_lake_v10.txt`, Core 2):**
   - **Layer 1 (Cross-OS Bit-Identity, 100k pure-int steps, 0 `libm`):** **`alarms=86 | final_L=71928 | PURE_Q16_FNV64=0x9a227b3c8fef43a0`** — **100% bit-identical** across Windows MSVC (AMD Zen 2) and Linux GCC (Intel Arrow Lake), as are all `5/5` Layer 2 `Q16_FNV64` hashes!
   - **Layer 2 (Monte Carlo, 25,000 streams, $T=200$, $A=4000$, $T/A=5.00\%$):**
     - $H_0$ FAR: Peeking-$Z$ **`34.66%`** (`[33.34%, 36.00%]`) vs. **`SR-Q16` `2.52%`** (`[2.10%, 2.99%]`, Fisher $p < 10^{-300}$)
     - Earlier alarms across all 25,000 trials: **`0 / 25,000`** (`99.988%` exact $\tau$ match with `SR-FP64`)
   - **Layer 3 (Live Bare-Metal CI Stream, $T=120$, $+2.0\%$ at $t=61$, $A=2400$):** `0` null false alarms on both hosts (`max_L=4.154` Win / `7.738` Linux `< 7.783`); Windows detects $+2.0\%$ at **`tau=62` (delay 2 steps, exact match with `SR-FP64`)**; Linux under `governor=powersave` (`loadavg=1.17`) records an identical P-state pre-change transient at `tau=10` in both `SR-Q16` and `SR-FP64` (`match=EXACT`), illustrating the non-Gaussian DVFS construct threat.
   - **Layer 4 (ABBA Perf, $N=65,536$, $r=15$, identical `56` alarms):**
     - **Windows 11 / AMD Zen 2 / MSVC 19.50:** `6.25 ns/step` (**`160.0 M steps/s`**) vs. `31.99 ns/step` (`31.3 M steps/s`) → **`5.125x`** (`[5.076, 5.140]`, `rIQR=1.36% [PASS]`, Wilcoxon $p=6.10\times 10^{-5}$, Cliff $\delta=+1.00$)
     - **Linux 7.0 / Intel Core Ultra 9 275HX / GCC 15.2.0:** `4.26 ns/step` (**`234.8 M steps/s`**) vs. `21.36 ns/step` (`46.8 M steps/s`) → **`5.031x`** (`[4.994, 5.043]`, `rIQR=1.02% [PASS]`, Wilcoxon $p=6.10\times 10^{-5}$, Cliff $\delta=+1.00$)

---

## Reproducing Locally

### Windows (MSVC Developer Command Prompt)
```bat
build_msvc.bat
python verify_sr_z3.py
```

### Linux / macOS (GCC / Clang)
```bash
make test
make prove
```

### Static ISA Gate Verification
Using `isa_gate.py` from [merun-labs/isa-gate-c17](https://github.com/merun-labs/isa-gate-c17) (ZND-06):
```bash
python3 isa_gate.py --strict sr_q16_tu_gcc.asm
```

---

## Repository Layout

- `sr_q16.h` — Header-only Zero-FP ISO C17 Shiryaev–Roberts library
- `sr_q16_lut.h` — Auto-generated & 50-digit Decimal verified `769`-entry (`1,538 B`) conservative LUT
- `sr_q16_tu.c` — Isolated Zero-FP translation unit for strict ISA Gate auditing
- `sr_bench.c` — Four-layer verification, Monte Carlo, live hardware CI stream, and ABBA benchmark harness
- `verify_sr_z3.py` — Exhaustive 50-digit Decimal LUT auditor and five-theorem `Z3` SMT proof suite
- `results/` — Archived raw bare-metal verification, ISA Gate, and benchmark logs
- `paper/` — Twin bilingual preprints (`ZND-26_ZeroFP_Q16_Shiryaev_Roberts_Z3_EN.pdf` and `ZND-26_Shiryaev_Roberts_Q16_ZeroFP_Z3_PT-BR.pdf`)

---

## Author & Disclosure

- **Author:** R. Morbeck — Merun Labs, Brasília, DF, Brazil ([ORCID 0009-0009-8291-4263](https://orcid.org/0009-0009-8291-4263))
- **AI Assistance Disclosure:** AI coding and editorial assistants were used for boilerplate drafting, LaTeX typesetting, and review checklists; all mathematical proofs, Z3 SMT verification runs, static disassembly audits, and bare-metal hardware measurements were executed and verified deterministically on local machines.
