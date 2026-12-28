# NoDSS (`v1.0.0`)

Receive-only, bare-`$5` ESP32-S3 **single-capture Joint 4G LTE + 5G NR Rel-16 Dynamic Spectrum Sharing (DSS) Coexistence & 5G NR Vector Signal Analyzer** — **zero modem, zero Wi-Fi/BLE TX, zero external SDR hardware, zero PII**.

- **Pure C11, NASA Power-of-Ten compliant:** `P10_FN_LEN_CHECK bad=0 while=0 alloc=0` (`<= 60` lines/fn, bounded loops, zero dynamic allocation inside DSP, zero global mutable state).
- **`0 B` `.data` / `0 B` `.bss` (host & Xtensa ESP32-S3):** `nodss_nr_vsa.o = 8,841 B`, `nodss_mbsfn.o = 4,874 B`, caller-allocated `nodss_ws_t`; full firmware `nodss_fw.bin = 273,024 B` (`91%` free, `no_tx.cmake` PASS).
- **Strict privacy invariant:** outputs only PHY-layer metrics (`PCI`, `SFN`, `k_SSB`, `CORESET#0`, `SS0`, `CFO`, `Δt`, `EVM`, `SINR`, `MBSFN` CRS-blanking drop). Never stores or prints `PLMN`, `MCC/MNC`, `TAC`, `CellID`, or `C-RNTI`.

## What It Measures

1. **Single-capture `16 MS/s` (`46,080` words = `2.880 ms`) Joint LTE + 5G NR Lock (`nodss_coexist_16m`):**
   - Decodes **4G LTE `PSS/SSS/PBCH-MIB`** (`PCI`, `SFN`, `NPRB`, `ports`, `CFO`) AND **5G NR `15 kHz` FR1 `PSS/SSS/PBCH-DMRS/Polar-MIB`** (`PCI`, Case A `beam 0..3`, `SFN`, `half_frame`, `k_SSB`, `CORESET#0`, `SS0`, `dmrs_pos`) from the **exact same `2.88 ms` raw 10-bit IQ burst**.
   - Sub-sample parabolic PSS refinement + PSS-to-SSS phase-slope CFO correction yields nanosecond-scale relative frame alignment (`Δt_us`) and ppm relative clock skew (`Δf_ppm`).
   - Maps `SS0` using **3GPP TS 38.213 v16.12.0 Table 13-11** (including Rel-16 DSS entries `SS0=8..15`, e.g. `SS0=11 -> O=0, M=1, first_sym=2`).
   - Verifies DSS clock/timing invariants (`shared_clock`: `|Δf_ppm| <= 0.15`, `frame_aligned`: `|Δt_us| <= 2.5`).
2. **5G NR Vector Signal Analyzer (`nodss_nr_vsa_16m`):**
   - Linear left/right bracket interpolation over the `144` `PBCH-DMRS` REs across `l=1..3` for unbiased QPSK equalization across all `432` PBCH data REs (`pbch_evm_pct` + IQ12 constellation).
   - Adjacent-DMRS differential `ss_sinr_db` and normalized `ss_rsrp_db`.
3. **10-Subframe (`SF 0..9`) `40 MS/s` Rel-16 MBSFN CRS-Blanking & NR Overlap Monitor (`nodss_analyze_sf_40m`):**
   - Separately estimates **coherent Port-0 LTE CRS signal power** (subtracting adjacent-pilot noise/interference variance `E[|H|^2] - 0.5 E[|ΔH|^2]`) on `l=0` vs data symbols `l ∈ {4, 7, 11}`.
   - Rejects incoherent NR PDSCH energy sitting on top of muted LTE CRS tones (`+24.4..+24.7 dB` blanking drop even under full-power NR overlap).
   - Enforces the FDD rule that control subframes `SF ∈ {0, 4, 5, 9}` are never misclassified as MBSFN.
   - Measures per-symbol power excess (`nr_excess_data_db`) inside the NR SSB/CORESET#0 overlap PRBs vs outer LTE PRBs.

## Independent Host Cross-Validation (`make test` & `make asan` — PASS)

Tested against a **completely independent Python/NumPy 3GPP TS 36.211 + TS 38.211/38.212 forward waveform generator** (`tests/independent_3gpp_ref.py`, zero shared C synthesizer code):

- **Joint `16 MS/s` capture (`LTE PCI=415 SFN=312` + `NR PCI=156 beam=2 SS0=11` at `+450 kHz`, injected `Δt=+0.400 µs`, `Δf=+0.0200 ppm`):**
  - Both MIBs decoded simultaneously (`lte.mib=True`, `nr.mib=True`, `ss0_sym=2`, `slot_a=2`, `slot_b=3`).
  - Recovered `Δt = +0.409 µs` (`+9 ns` error), `Δf = +0.0158 ppm` (`-0.0042 ppm` error), `dss = True`.
- **5G NR VSA Calibration Sweep:**
  - `30 dB` SNR: `evm = 4.36%` (exp `3.16%`), `sinr = 28.58 dB`
  - `22 dB` SNR: `evm = 10.39%` (exp `7.94%`), `sinr = 21.34 dB`
  - `15 dB` SNR: `evm = 21.78%` (exp `17.78%`), `sinr = 15.39 dB`
- **10-Subframe `40 MS/s` MBSFN CRS-Blanking Sweep (`mbsfn_mask = 0b0010001110`, `0` FP / `0` FN):**
  - Normal LTE (`SF 0,4,5,6,8,9`): `drop = -0.01..+0.00 dB`, `nr_ex = +0.02..+0.03 dB`.
  - Empty MBSFN (`SF 1,7`): `drop = +52.83..+59.77 dB`, `nr_ex = -0.01..+0.13 dB`.
  - NR-loaded MBSFN (`SF 2,3`): `drop = +24.36..+24.72 dB`, `nr_ex = +9.07 dB`.
- **Adversarial & Null Controls:**
  - Pure AWGN: `lte.ok=False`, `nr.ok=False`.
  - LTE-only: `lte.mib=True`, `nr.ok=False`.
  - Async NR (`+1250.0 µs`, `+3.500 ppm`): recovered `+1249.967 µs`, `+3.5009 ppm`, `shared_clk=False`, `aligned=False`.
  - FDD control `SF 5` with muted data CRS: `ctrl=True`, `mbsfn=False`, `drop=+57.72 dB`.

## First Live Bare `M5StickS3` Run (`data/nodss_v1.0.0_live.json`, PARTIAL)

Completed end-to-end in `5.74 s` (`nodss_fw v1.0.0`, `0` crashes, `no_tx.cmake` PASS, full `8 MiB` flash restored byte-for-byte afterward):

- **`1937.5 MHz` (`Band 2 PCS` control):** Locked LTE `PCI=156`, `SFN=370`, `75-PRB`, `2-port`, `cfo=-18.0 Hz`; `2/10` subframes captured cleanly (`SF 3`: `cfi=1`, `drop=0.12 dB`, `s0=12.03 dB`, `sd=16.25 dB`, `nr_ex=+4.78 dB`; `SF 7`: `cfi=1`, `drop=0.15 dB`, `s0=13.90 dB`, `sd=6.42 dB`, `nr_ex=-0.45 dB`; `nr.ok=false` expected on non-NR carrier).
- **`2120.0 MHz` (`n66` DSS) & `1975.0 MHz` (`n25` DSS):** Honest null — `lock_lte_and_ppb` returned `false` within `max_tries=4` (`4 × 2.88 ms` random captures), and `sweep_mbsfn_40m` lacked `dcyc` frame-timing feedback (explaining why only `SF 3, 7` stayed aligned on `1937.5 MHz`).
- **Next live iteration:** raise `lock_lte_and_ppb` tries (`4 -> 16`), add `dcyc` frame-timing lock across `probe_coexist_16m` + `sweep_mbsfn_40m`, and emit per-carrier `[NODSS]` diagnostic lines to capture joint live `LTE + NR` DSS proof on `2120.0 / 2120.450 MHz` and `1975.0 / 1975.450 MHz`.

## Build & Verify

```sh
make test
make asan
```

## License

AGPL-3.0-or-later. Strictly receive-only.
