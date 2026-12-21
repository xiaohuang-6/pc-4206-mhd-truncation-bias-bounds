# PC-004206 (Partial Result): Truncation, Dissipation-Bias, and Symmetry Bounds for Balanced Strong MHD Turbulence

This package gives a **partial result** for **PC-004206** (*Asymptotic perpendicular inertial-range spectral slope ($-5/3$ versus $-3/2$) in strong incompressible MHD turbulence*).

> **Scope:** This work does **not** settle the asymptotic $-5/3$ (Goldreich–Sridhar) vs $-3/2$ (Boldyrev / Mallet–Schekochihin) inertial-range spectral slope or whether scale-dependent alignment persists as $\nu = \eta \to 0$ below the tearing-disruption scale. It provides certified analytical theorems (265-bit `flint.arb` ball arithmetic with outward rounding) and an audited reanalysis of seven 3D pseudospectral MHD DNS runs ($\mathrm{Re}_{\mathrm{eff}} \le 4281$ resolved; up to $23793$ unresolved).

## Headline Certified Results

1. **Galerkin truncation & per-shell modal ceilings (Theorem 1):** Exact $2/3$-rule spherical dealiasing energy conservation; rigorous per-shell modal dissipation-closure ceiling $\alpha_{\max}^{\mathrm{modal}}$ over all retained shells $[k_1, K_{\max}]$ (including shell $43$ at $N=128$, $N_{2D}(43)=40, k_\perp^2\in[1808,1818]$) alongside shell-center statistics $\alpha_{\max}^{\mathrm{sc}}$ on $[k_1, K_{\mathrm{int}}]$; Corollary 1.1 scoped to excess *somewhere* above the anchored extrapolation; continuum analogies $K\eta_K \ge (2/3)^{3/4}(f_\perp/C_K)^{3/4}$ ($(2/3)^{3/4}\in[0.737787, 0.737788]$) and $K\ell_{\mathrm{res}} \ge (3/4)^{2/3}(f_\perp/C_B)^{2/3}$ ($(3/4)^{2/3}\in[0.825481, 0.825482]$); incomplete-Gamma fractions $Q((3-p)/\gamma, \beta(K\eta_K)^\gamma)$ **conditional on the prescribed continuum spectral model** ($15\%\text{–}22\%$ model tail at $K_{\mathrm{int}}\eta_K\in[0.333, 0.401]$ vs $\le 0.302\%$ at $[1.098, 1.150]$); Gauss-circle `lround` jump $10/7\in[1.4285, 1.4286]$ between $k=4$ and $k=5$; and Jensen inflation of time-averaged $k_{\max}\eta_K$ (up to $+10.96\%$).
2. **Viscous-dissipation OLS bias & asymptotic inconsistency (Theorem 2):** Exact identity $\hat{s}_{\mathrm{OLS}} = -p - \beta\,\mathrm{Cov}_w(\ln k, (k\eta_K)^\gamma)/\mathrm{Var}_w(\ln k) < -p$. Under uniform-$k$ OLS on $[k_1, \rho K]$ at fixed $K\eta_K$, the bias converges to $-\frac{\gamma}{(\gamma+1)^2}\beta(\rho K\eta_K)^\gamma < 0$ ($-69/80 = -0.8625$ at $\gamma=1,\beta=6,\rho=0.5,K\eta_K=1.15$) and **never vanishes** as $N\to\infty$; log-uniform OLS decays only as $6/(\gamma\ln^2(1/\delta))$. Separating $-5/3$ from $-3/2$ within half-gap $1/12$ over 1 decade ($k_1=4,\beta=6,\gamma=1,K\eta_K=1.15$) requires $N \ge 4231$ (uniform-$k$) or $N \ge 3579$ (log-uniform); over 2 decades, $N \ge 29068$ / $16306$.
3. **RMHD symmetry, alignment geometry, and linearized OU+Alfvén forcing (Theorem 3):** Exact tearing-separation exponent $\zeta_{\mathrm{res}}-\zeta_D = \frac{9\delta}{4(1+\delta)(2+5\delta)}$ (sharp asymptotic threshold $\delta>0$; $2/21$ at $\delta=1/8$; bare scaling factor $\mathrm{Rm}^{2/21}(1+\mathrm{Pm})^{-2/7}\in[1.8211,1.8212]$ at $\mathrm{Rm}_{\mathrm{eff}}=4331.14,\mathrm{Pm}=1$ reported strictly within model assumptions without $O(1)$ prefactors or measured $\ell_{\mathrm{CB}}$); corrected pointwise alignment–cross-helicity–residual-energy bounds ($\sin\theta^{ub}\ge\sin\theta \iff |\sigma_r|\ge|\sigma_c|\text{ or }\mathbf{a}\parallel\mathbf{b}$, verified exactly on $\mathbf{a}=(2,0,0), \mathbf{b}=(1,0,0)$); and exact continuous/discrete linearized OU+Alfvén injection theorem ($8\varepsilon_{\mathrm{nom}}\times 4/29 = 64/145 \in [0.441379, 0.441380]$, compared strictly as a model-level check against $\bar\varepsilon = 0.42971$ and budget proxies $\bar\varepsilon+\widehat{dE/dt}_{\mathrm{OLS}} = 0.44152$ since direct forcing work is not archived).
4. **Finite-sample seven-run DNS audit (Theorem 4):**
   - All 3 unresolved runs ($K_{\mathrm{int}}\eta_K = 0.333\text{–}0.401$) have $\hat{s}_{w,c} < -\alpha_{\max}^{\mathrm{modal}}$ (incl. shell $43$ at $N=128$: $-2.0200 < -2.0040$, $-1.9187 < -1.9065$, $-1.8748 < -1.8071$), rising dissipation tails ($D_{\mathrm{tail}} = 1.033\text{–}1.653$), and depressed/negative $\beta_{\gamma=1}$ ($+0.851, -0.578, -2.322$).
   - Matched-$\nu = 8\times 10^{-4}$ refinement ($N: 192 \to 256$) shifts default-window `slope_wide` from $-1.9441$ to $-2.0690$ ($\Delta = -0.1248$) and $D_{\mathrm{tail}}$ from $1.322$ to $0.867$, but shrinks on common physical wavenumbers to $\Delta = -0.0617$ on $[4, 32]$ and $-0.0327$ on $[5, 22]$ (short transient runs, within-fit OLS SEs only).
   - Resolved runs ($K_{\mathrm{int}}\eta_K = 1.098\text{–}1.150$, $\mathrm{Re}_{\mathrm{eff}} = 1700, 2935, 4281$) give `slope_wide`: $-3.2971 \to -3.0832 \to -2.8989$ (matched algebraically to $+0.0114\text{–}0.0170$ by Theorem 2 applied to the $\gamma=1$ fits $\beta_{\gamma=1} = 6.421 \to 6.096 \to 5.714$, $p_{\gamma=1} = 1.513 \to 1.527 \to 1.560$), `align_perp`: $0.0954 \to 0.1125 \to 0.1216$, and `kpar`: $0.7124 \to 0.7724 \to 0.8048$ (global-frame field-line wandering: $k_{\parallel,\mathrm{rms}}(30)/30 \approx (0.531\text{–}0.542)\,b_{\mathrm{rms}}/B_0$ vs $1/\sqrt{3}\approx 0.577$). Varying $\gamma \in [0.75, 2.00]$ moves $p$ across $[0.939, 2.514]$ at $N=256$ (lower RMSE at $\gamma=0.75$), showing strong cutoff-model sensitivity in these finite-sample fits (with no local-frame $\chi$, no $S_2^u$ plateau, and nonzero transient drift).

## Files

- `proof.md` — full proofs, certified bounds, audited seven-run table, and verified references.
- `data/dns_runs.json.gz` — sanitized deterministic archive of all 7 DNS outputs (SHA-256 `e21b7191075f74e434884f8802567b2689587fcdc29ae251c36900cf02e0be56`).
- `verify.py`, `verify.sh` — self-contained verifier (`python3` + `python-flint`) with 7/7 negative/tamper self-tests (unexpected-pass assertion strictly outside `except AssertionError`, meta-check included).
- `check_output.txt` — exact stdout of `sh verify.sh`.
- `candidate.json`, `log.md` — structured metadata and provenance log.

## Reproduction

```sh
sh verify.sh
```

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification (with revision-1 follow-up logged in [trace/revision_1_events.jsonl](trace/revision_1_events.jsonl)). Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
