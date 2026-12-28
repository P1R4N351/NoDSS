# NoDSS (`v1.0.0`)

Receive-only, bare-`$5` ESP32-S3 **single-capture Joint 4G LTE + 5G NR Rel-16 Dynamic Spectrum Sharing (DSS) Coexistence & 5G NR Vector Signal Analyzer** — **zero modem, zero Wi-Fi/BLE TX, zero external SDR hardware, zero PII**.

- **Pure C11, NASA Power-of-Ten compliant:** `P10_FN_LEN_CHECK bad=0 while=0 alloc=0` (`<= 60` lines/fn, bounded loops, zero dynamic allocation inside DSP, zero global mutable state).
- **`0 B` `.data` / `0 B` `.bss` (host & Xtensa ESP32-S3):** `nodss_nr_vsa.o = 8,841 B`, `nodss_mbsfn.o = 5,237 B`, caller-allocated `nodss_ws_t`; full firmware `nodss_fw.bin = 275,376 B` (`91%` free, `no_tx.cmake` PASS).
- **Strict privacy invariant:** outputs only PHY-layer metrics (`PCI`, `SFN`, `k_SSB`, `CORESET#0`, `SS0`, `CFO`, `Δt`, `EVM`, `SINR`, `MBSFN` CRS-blanking drop). Never stores or prints `PLMN`, `MCC/MNC`, `TAC`, `CellID`, or `C-RNTI`.

## Live Bare `M5StickS3` Proof (`data/nodss_v1.0.0_live.json`)

All captures ran on a bare `M5StickS3` PCB antenna (`nodss_fw v1.0.0`, `no_tx.cmake` PASS, `0` crashes, full `8 MiB` flash restored byte-for-byte afterward).

### 1. Single-Capture Joint `4G LTE + 5G NR` DSS (`2120.0 / 2120.450 MHz`, Band 4 + n66)
From the **exact same `2.880 ms` (`46,080`-word) `16 MS/s` raw-IQ capture** (`i=0`):
- **4G LTE:** `PCI=156`, `SFN=644`, `SF=0`, `100-PRB`, `4-port`, `MIB OK`, `cfo_hz=+250.0` (PLL residual)
- **5G NR:** `PCI=156`, `beam=2`, `SFN=644`, `half=0`, `k_SSB=6`, `CORESET#0=7`, `SS0=11` (Rel-16 `first_sym=2`, `slots 2/3`), `MIB OK`, `ss_rsrp=-47.42 dB`, `ss_sinr=+13.74 dB`, `pbch_evm=27.26%`, `cfo_hz=+1116.5`
- **Co-timing:** **`both_mib=true`**, **`half_match=true`**, **`sfn_delta=0`**, **`d_frame_us=-0.160 µs`** (`160 ns` alignment, `aligned=true`)
- **Candid clock-skew note:** `d_cfo_hz=+866.5 Hz` (`+0.4087 ppm`, flagging `shared_clk=false` against the `0.15 ppm` gate) because `nodss_coexist_16m` reused `esp_sdr_get_lo_residual_hz()` for `lte.cfo_hz` instead of re-measuring LTE CFO inside the same `2.88 ms` capture while `nr.cfo_hz` measured live `PSS->SSS` phase slope. Re-measuring `lte.cfo_hz` directly from the `16 MS/s` burst is queued to close that measurement bias.

### 2. Live `10/10` Subframe `40 MS/s` Rel-16 MBSFN CRS-Blanking (`20/20` captures per carrier)
- **`2120.0 MHz` (Band 4 + n66 DSS, `valid_mask = 0b1111111111`):**
  - **Live MBSFN detected on `SF 6`:** `cfi=2`, `s0_db=+21.6 dB`, `sd_db=-24.4 dB`, **`mbsfn_drop_db=+43.61 dB`** (Port-0 CRS present in `l=0`, muted in `l=4,7,11`).
  - All other 9 subframes (`SF 0..5, 7..9`): `drop_db = -1.02..+0.20 dB` (non-MBSFN).
  - Overlap PRB excess power: `SF 3 = +10.19 dB`, `SF 5 = +5.38 dB`, `SF 9 = -12.50 dB` (likely sparse outer/inner LTE load).
- **`1937.5 MHz` (Band 2 LTE control, `PCI=156`, `75-PRB`, `2-port`, `valid_mask = 0b1111111111`):**
  - **`mbsfn_mask = 0` (`0/10` false positives):** every single subframe `drop_db` fell in **`-0.25..+0.25 dB`**.

### 3. Additional Live `5G NR` Direct VSA Captures (`both_mib=false`, standalone)
- **`1975.450 MHz` (`n25` DSS):** `NR PCI=156`, `beam=1`, `SFN=510`, `k_SSB=6`, `CORESET#0=7`, `SS0=8` (`first_sym=0`, `slots 2/3`), `MIB OK`, `ss_rsrp=-49.43 dB`, `ss_sinr=+11.70 dB`, `pbch_evm=36.52%`. (Honest null: `1975.0 MHz` LTE missed sync with `max_pss=0.126`.)
- **`2174.550 MHz` (`n66`):** `NR PCI=874`, `beam=0`, `SFN=216`, `k_SSB=6`, `CORESET#0=6`, `SS0=4`, `MIB OK`, `ss_rsrp=-69.50 dB`, `ss_sinr=-0.24 dB`, `pbch_evm=95.25%` (low-SNR edge decode).

## Independent Host Cross-Validation (`make test` & `make asan` — PASS)

Tested against an independent Python/NumPy 3GPP TS 36.211 + TS 38.211/38.212 forward waveform generator (`tests/independent_3gpp_ref.py`, zero shared C synthesizer code):

- **Joint `16 MS/s` (`LTE PCI=415 SFN=312` + `NR PCI=156 beam=2 SS0=11`, `Δt=+0.400 µs`, `Δf=+0.0200 ppm`):** both MIBs OK, `Δt = +0.409 µs` (`+9 ns` err), `Δf = +0.0158 ppm` (`-0.0042 ppm` err), `dss = True`.
- **5G NR VSA calibration sweep:** `30 / 22 / 15 dB` -> `evm = 4.36% / 10.39% / 21.78%` (exp `3.16% / 7.94% / 17.78%`), `sinr = 28.58 / 21.34 / 15.39 dB`.
- **10-SF `40 MS/s` MBSFN sweep (`mbsfn_mask = 0b0010001110`, `0` FP / `0` FN):** normal `-0.01..+0.00 dB`, empty MBSFN `+52.83..+59.77 dB`, NR-loaded MBSFN `+24.36..+24.72 dB` (`nr_ex = +9.07 dB`).
- **Adversarial & null controls:** AWGN rejected, LTE-only `nr.ok=False`, async NR (`+1250 µs`, `+3.5 ppm`) measured `+1249.967 µs` / `+3.5009 ppm` (`shared_clk=False, aligned=False`), FDD control `SF 5` with muted CRS rejected (`mbsfn=False`).

## Build & Verify

```sh
make test
make asan
```

## License

AGPL-3.0-or-later. Strictly receive-only.
