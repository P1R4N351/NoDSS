# NoDSS (`v1.0.0`)

Receive-only, bare-`$5` ESP32-S3 **single-capture Joint 4G LTE + 5G NR Rel-16 Dynamic Spectrum Sharing (DSS) Coexistence & 5G NR Vector Signal Analyzer** — **zero modem, zero Wi-Fi/BLE TX, zero external SDR hardware, zero PII**.

- **Pure C11, NASA Power-of-Ten compliant:** `P10_FN_LEN_CHECK bad=0 while=0 alloc=0` (`<= 60` lines/fn, bounded loops, zero dynamic allocation inside DSP, zero global mutable state).
- **`0 B` `.data` / `0 B` `.bss` (host & Xtensa ESP32-S3):** `nodss_nr_vsa.c.obj = 9,346 B`, `nodss_mbsfn.c.obj = 5,302 B`, `novsa_sync.c.obj = 14,544 B`, caller-allocated `nodss_ws_t`; full firmware `nodss_fw.bin = 278,384 B` (`91%` free, `no_tx.cmake` PASS, SHA-256 `288351d273632f9acf74b6e3502e0489603670a572b70ebc6aa61f4cfb66cdd7`).
- **Strict privacy invariant:** outputs only PHY-layer metrics (`PCI`, `SFN`, `k_SSB`, `CORESET#0`, `SS0`, `CFO`, `dmrs_cfo_res_hz`, `Δt`, `EVM`, `SINR`, `MBSFN` CRS-blanking drop). Never stores or prints `PLMN`, `MCC/MNC`, `TAC`, `CellID`, or `C-RNTI`.

## v1.0.1 report format

The coexistence report separates the frequency and half-frame timing threshold (`timing_freq_compatible`) from the stricter `dss` flag, which additionally requires both MIBs to decode and agree on the half-frame and SFN. These are receiver comparison flags. Distinct nodes can have different SFN counters. Incomplete or nonfinite measurements are `null`. Compare CFO and timing only when both MIBs validate.

The published v1.0.0 captures below use the older field semantics and are preserved as recorded. See the v1.0.1 release for new verification results.

## Live Bare `M5StickS3` Proof (`data/nodss_v1.0.0_live.json`)

All captures ran on a bare `M5StickS3` PCB antenna (`no_tx.cmake` PASS, `0` crashes, full `8 MiB` flash restored byte-for-byte after every run).

### 1. Single-Capture Joint `4G LTE + 5G NR` DSS (`2120.0 / 2120.450 MHz`, Band 4 + n66)
From the **exact same `2.880 ms` (`46,080`-word) `16 MS/s` raw-IQ capture** (`COEX i=0`, `data/nodss_v1.0.0_live.json`):
- **4G LTE:** `PCI=156`, `SFN=58`, `SF=0`, `100-PRB`, `4-port`, `MIB OK`, `cfo_hz=+79.5` (same-subcarrier `0.5 ms` Port-0 CRS CFO)
- **5G NR:** `PCI=156`, `beam=2`, `SFN=58`, `half=0`, `k_SSB=6`, `CORESET#0=7`, `SS0=11` (Rel-16 `first_sym=2`, `slots 2/3`), `MIB OK`, `ss_rsrp=-45.37 dB`, `ss_sinr=+12.68 dB`, `pbch_evm=29.53%`, `cfo_hz=+930.7`, `dmrs_cfo_res_hz=-16.4`
- **Co-timing:** **`both_mib=true`**, **`half_match=true`**, **`sfn_delta=0`**, **`d_frame_us=-0.011 µs`** (`11 ns` alignment, `aligned=true`)

### 2. Live 2×2 RF Carrier-Offset Finding (`+797..+851 Hz`, `+0.38..+0.40 ppm`)
Across three independent live captures on `2120.0 / 2120.450 MHz`, `n66` NR remained `~+715..+739 Hz` above the hardware LO residual and `+797..+851 Hz` above `Band 4` LTE despite `11–160 ns` frame alignment (`shared_clk=false` at the strict `0.15 ppm` gate):
- **Run A (initial, `lo_res=+378 Hz`):** `nr=+1116.5 Hz`, `nr - lo_res = +738.5 Hz`, `d_frame_us=-0.160 µs`
- **Run B (`lo_res=-286 Hz`):** `lte=-367.9 Hz`, `nr=+429.2 Hz`, `d_cfo_hz=+797.1 Hz` (`+0.3760 ppm`), `d_frame_us=+0.118 µs`
- **Run C (`data/nodss_v1.0.0_live.json`, `lo_res=+211 Hz`):** `lte=+79.5 Hz`, `nr=+930.7 Hz`, `d_cfo_hz=+851.2 Hz` (`+0.4015 ppm`), `d_frame_us=-0.011 µs`, **`dmrs_cfo_res_hz=-16.4 Hz`**

Both instrument-fault hypotheses were tested live and refuted:
- **Hypothesis A (`PSS -> SSS` TX phase step): refuted.** Independent Port-4000 `PBCH DMRS` (`sym 1 -> sym 3`) residual CFO was `-16.4 Hz` (`COEX`) and `-18.8 Hz` (`DIAG_NR0`).
- **Hypothesis B (`16 MS/s` sample-clock skew mixing `+450 kHz`): refuted.** Tuning the LO directly to `2120.450 MHz` (`nr_off_hz=0`, same `ppb=-3195`, `lo_res=+460 Hz`) still measured `cfo=+1409.5 Hz` (`+949.5 Hz` above `lo_res`, `dmrs_cfo_res_hz=-18.8 Hz`), consistent with `~1.2 s` XTAL warm-up rather than collapsing toward `0 Hz`.
- **Cross-band control:** `1975.450 MHz` (`n25`, `ppb=0`, `lo_res=+247 Hz`) measured `cfo=+6541.5 Hz` (`+3.186 ppm`, matching `2120.0` LTE `SYNC ppb=-3195` within `-17.1 Hz`), and warm `1937.5 MHz` LTE tracked `lo_res=+131 Hz` within `±14 Hz` (`121.0, 117.0, 134.8, 134.2, 119.1 Hz`). The `+0.40 ppm` offset is specific to the live `2120.450 MHz` `n66` carrier on air.

### 3. Live Dynamic `40 MS/s` Rel-16 MBSFN CRS-Blanking (`20/20` captures per carrier, 4 runs)
- **`2120.0 MHz` (Band 4 + n66 DSS, `valid_mask = 0b1111111111` on all 4 runs):**
  - Run 1: `mask=64` (`SF 6`, `+43.61 dB`)
  - Run 2: `mask=70` (`SF 1 +45.51 dB`, `SF 2 +39.32 dB` with `nr_ex=+7.03 dB`, `SF 6 +40.73 dB`)
  - Run 3: `mask=4` (`SF 2`, `+37.61 dB`)
  - Run 4 (`data/nodss_v1.0.0_live.json`): `mask=68` (`SF 2 +39.26 dB` with `nr_ex=+6.72 dB`, `SF 6 +14.42 dB`), `ctrl_max=+0.11 dB`
- **`1937.5 MHz` (Band 2 LTE control, `PCI=156`, `75-PRB`, `2-port`, `valid_mask = 0b1111111111`):**
  - **`mbsfn_mask = 0` (`0/40` false positives across all 4 runs).**

### 4. Additional Live `5G NR` Direct VSA Captures (`both_mib=false`, standalone)
- **`1975.450 MHz` (`n25`):** `NR PCI=156`, `beam=1`, `SFN=924`, `k_SSB=6`, `CORESET#0=7`, `SS0=8` (`first_sym=0`, `slots 2/3`), `MIB OK`, `ss_rsrp=-46.37 dB`, `ss_sinr=+13.02 dB`, `pbch_evm=28.42%`, `dmrs_cfo_res_hz=-67.9 Hz`. (Candid null: `1975.0 MHz` LTE missed sync with `max_pss=0.133`.)
- **`2174.550 MHz` (`n66`):** Candid null in Run 4 (`ok=false, mib=false`); decoded `PCI=874, beam=0, SFN=216, sinr=-0.24 dB, evm=95.25%` at weak edge SNR in Run 1.

## Independent Host Cross-Validation (`make test` & `make asan` — PASS)

Tested against an independent Python/NumPy 3GPP TS 36.211 + TS 38.211/38.212 forward waveform generator (`tests/independent_3gpp_ref.py`, zero shared C synthesizer code):

- **TEST 1 — Joint `16 MS/s` (`LTE PCI=415 SFN=312` + `NR PCI=156 beam=2 SS0=11`, `Δt=+0.400 µs`, `Δf=+0.0200 ppm`):** both MIBs OK, `Δt = +0.409 µs` (`+9 ns` err), `Δf = +0.0182 ppm`, `dss = True`.
- **TEST 2 — 5G NR VSA calibration sweep:** `30 / 22 / 15 dB` -> `evm = 4.36% / 10.39% / 21.78%` (exp `3.16% / 7.94% / 17.78%`), `sinr = 28.58 / 21.34 / 15.40 dB`.
- **TEST 3 — 10-SF `40 MS/s` MBSFN sweep (`mbsfn_mask = 0b0010001110`, `0` FP / `0` FN):** normal `-0.01..+0.00 dB`, empty MBSFN `+52.83..+59.77 dB`, NR-loaded MBSFN `+24.36..+24.72 dB` (`nr_ex = +9.07 dB`).
- **TEST 4 — Null & adversarial controls:** AWGN rejected, LTE-only `nr.ok=False`, async NR (`+1250 µs`, `+3.5 ppm`) measured `+1249.967 µs` / `+3.4994 ppm` (`shared_clk=False, aligned=False`), FDD control `SF 5` with muted CRS rejected (`mbsfn=False`).
- **TEST 5 — Dispersive multipath + non-zero LO residual (`PCI=156`, `SFN=644`, `cfo=+378.0 / +1116.5 Hz`, `tau=0.0..2.8 µs`):** `8/8` cases `both_mib=True`, `shared_clk=True`, `dss=True`, `d_cfo = -11.7..-0.3 Hz`, `|dmrs_cfo_res_hz| <= 40.0 Hz`.

## Build & Verify

```sh
make test
make asan
```

## License

AGPL-3.0-or-later. Strictly receive-only.

---

## v1.0.2 — SenseCAP Watcher `ota_2` Trial-Slot Port (Indoor Lab)

Added dual-board `SDR_BOARD=sensecap-watcher` support (`watcher_trial.{h,c}`, `watcher_trial_model.h`, `partitions_sensecap_watcher_ota2.csv`, `sdkconfig.sensecap-watcher`) with fail-closed `ota_2` auto-return (`PIRANESI_TRIAL_SLOT_AUTO_RETURN_V2`), zero `nvs_flash_erase`, and PSRAM JSON archiving (`24,576 B` buffer). Build with:

```sh
cd firmware && idf.py -B build-watcher -DSDR_BOARD=sensecap-watcher set-target esp32s3 build
```

Live indoor lab (USB-cabled SenseCAP Watcher) capture via `watcher-vui 2.11.29` (`seq=55`, `111.3 s`, `cb_tripped=false`, auto-returned to `ota_1`, archived at `data/nodss_v1.0.2_watcher_zlab.json`, `7,932 B` on SD, SHA-256 `404da66140bdb3721352fab5e237c2079f6979381be07e9998bf2cbfee0d69e3`):

| Target (MHz) | LTE MIB | NR MIB | `Δt` (µs) / `Δf` (ppm) | `timing_freq_compatible` | MBSFN Mask / Drop |
|---:|---|---|---|---|---|
| 2120.000 | PCI 156, 100 PRB, SFN 258, `-650.2 Hz` | PCI 156, beam 2, SS0=11, SFN 258, `+167.1 Hz` (`SINR 11.32 dB`, `EVM 36.86%`) | `-0.167` / `0.386` | `false` (`> 0.15 ppm`) | `mask=64` (`SF6`, **`34.41 dB`**) |
| 1975.000 | `false` (`null`) | PCI 156, beam 1, SS0=8, SFN 644 (`SINR 13.72 dB`, `EVM 25.86%`) | `null` / `null` | `null` | `mask=0` |
| 1937.500 | PCI 156, 75 PRB, SFN 948 (control) | `false` (`null`) | `null` / `null` | `null` | `mask=0` |
| 2174.550 | `false` (`null`) | PCI 821, beam 0, SS0=4, SFN 196 (`SINR 5.24 dB`, `EVM 80.47%`) | `null` / `null` | `null` | `mask=0` |

`nodss-watcher-ota2-v1.0.2.bin`: `420,608 B`, SHA-256 `de37783fd7af16fb9fda34b3f23891b1aa5f8735859c005120346a094a065d6a`, `no_tx.cmake` PASS.

---

## Receive-Only (Default) vs Opt-In SoftSIM-Gated `RX/TX` Variant (`v1.1.0`)

- **Default build (`-DSDR_ENABLE_TX=OFF`):** 100% receive-only, enforced post-link by `no_tx.cmake` (`0` `esp_sdr_tx_*` / `esp_sdr_dac_*` symbols).
- **Opt-in `RX/TX` build (`-DSDR_ENABLE_TX=ON`):** Links `nodss_ul_probe.{h,c}` and `softsim_gate.{h,c}` (`0 B` static `.data/.bss`, zero compiled-in credentials). All TX operations **fail closed with `-EACCES`** until a valid 130-hex Onomondo/NoModem SoftSIM TLV is loaded into volatile RAM at runtime (e.g., via [`sim2softsim`](https://github.com/P1R4N351/sim2softsim) `uart_load.py`).
- **Capability:** Plans 3-step power-ramped 5G NR PRACH uplink probes (`gain 12 -> 15 -> 17`) with Octal-PSRAM fallback when no `"prach"` flash partition exists.
- **Measured indoor bench benchmarks (SenseCAP Watcher, ESP32-S3, 8 MB Octal PSRAM, Band 2 / n25 `PCI 156`, `PLMN 302-720`):**
  - 4G LTE B2 (`1937.5 / 1857.5 MHz`): `rar_ta=23–24` (`1,795.6–1,873.7 m`), `0 -> -3646 -> -2460 ppb` (`49–53 °C`), `cal=-4..+9` (`lr=0`), `rar_us=14.30–14.98 ms`, `enc_us=3.07–3.22 ms`, `4/5` `ph=1, ul=1` (`snr=8.7–13.9 dB`). Honest null: `got_ip=false` (`rar_us` alone exceeds `k=1` `13.0 ms` and `k=0` `5.0 ms` budgets).
  - 5G NR n25 (`1975.450 / 1890.320 MHz`): `3/3` SIB1 (`101 B`, CRC `62c6008e`), `3/3` Octal-PSRAM PRACH TX (`gain=12, 15, 17`, `err=0`). Honest null: `rc=-116` (no NR RAR in `ra_win=10`).

```sh
# Host tests (ASan/UBSan + zero .data/.bss)
make tx_test

# Default receive-only firmware (no_tx.cmake enforced)
idf.py -C firmware -B build-rx -DIDF_TARGET=esp32s3 build

# Opt-in SoftSIM-gated RX/TX firmware
idf.py -C firmware -B build-tx -DIDF_TARGET=esp32s3 -DSDR_ENABLE_TX=ON build
```
