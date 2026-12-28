#!/usr/bin/env python3
"""Independent Python/NumPy 3GPP TS 36.211 + TS 38.211/38.212 cross-validation
suite for NoDSS v1.0.0. Zero shared C synthesizer code."""

from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

FS_16M = 16_000_000.0
FS_30M = 30_720_000.0
FS_40M = 40_000_000.0
N_SPAN = 46_080

PBCH_G = [
    16, 23, 18, 17, 8, 30, 10, 6, 24, 7, 0, 5, 3, 2, 1, 4,
    9, 11, 12, 13, 14, 15, 19, 20, 21, 22, 25, 26, 27, 28, 29, 31,
]
PBCH_SUB = [
    0, 1, 2, 4, 3, 5, 6, 7, 8, 16, 9, 17, 10, 18, 11, 19,
    12, 20, 13, 21, 14, 22, 15, 23, 24, 25, 26, 28, 27, 29, 30, 31,
]
PBCH_INFO = [
    247, 447, 253, 254, 463, 255, 469, 367, 470, 479, 375, 379, 381, 471, 382, 383,
    473, 483, 415, 431, 474, 439, 475, 485, 441, 476, 443, 477, 486, 489, 444, 445,
    446, 478, 487, 490, 491, 492, 493, 494, 495, 497, 498, 499, 500, 501, 502, 503,
    504, 505, 506, 507, 508, 509, 510, 511,
]
LTE_CC_PERM = [
    1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
    0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
]


def gold_seq(c_init: int, n: int) -> np.ndarray:
    nc = 1600
    total = nc + n
    x1 = np.zeros(total, dtype=np.uint8)
    x2 = np.zeros(total, dtype=np.uint8)
    x1[0] = 1
    for i in range(31):
        x2[i] = (c_init >> i) & 1
    for i in range(total - 31):
        x1[i + 31] = x1[i + 3] ^ x1[i]
        x2[i + 31] = x2[i + 3] ^ x2[i + 2] ^ x2[i + 1] ^ x2[i]
    return x1[nc:] ^ x2[nc:]


def pack_iq10(iq: np.ndarray, path: Path) -> None:
    re = np.clip(np.rint(iq.real), -512, 511).astype(np.int32)
    im = np.clip(np.rint(iq.imag), -512, 511).astype(np.int32)
    words = (((re & 0x3FF) << 10) | (im & 0x3FF)).astype(np.uint32)
    words.tofile(path)


def lte_sym_start_30m(l: int) -> int:
    if l < 7:
        return 0 if l == 0 else 2208 + (l - 1) * 2192
    return 15360 if l == 7 else 17568 + (l - 8) * 2192


def lte_cp_30m(l: int) -> int:
    return 160 if l in (0, 7) else 144


def lte_add_sym(sig: np.ndarray, fs: float, sf_start_samp: float, l: int,
                n_sc: int, freqs_grid: np.ndarray, cfo_hz: float, amp: float) -> None:
    cp_s = lte_cp_30m(l) * (fs / FS_30M)
    tu_s = 2048.0 * (fs / FS_30M)
    t_cp0 = sf_start_samp + lte_sym_start_30m(l) * (fs / FS_30M)
    t_use0 = t_cp0 + cp_s
    i0 = max(0, int(math.floor(t_cp0)))
    i1 = min(len(sig), int(math.ceil(t_use0 + tu_s)))
    if i1 <= i0:
        return
    t = np.arange(i0, i1, dtype=np.float64)
    rel = (t - t_use0) / fs
    nz = np.nonzero(freqs_grid)[0]
    if len(nz) == 0:
        return
    df_k = (nz - n_sc // 2 + (nz >= n_sc // 2).astype(np.int64))
    # Map logical subcarrier k to signed frequency offset around DC (excluding DC)
    half = n_sc // 2
    signed_k = np.where(nz < half, nz - half, nz - half + 1).astype(np.float64)
    phases = 2.0 * np.pi * (signed_k[:, None] * 15000.0 + cfo_hz) * rel[None, :]
    wave = np.sum(freqs_grid[nz, None] * np.exp(1j * phases), axis=0)
    # Apply global CFO phase continuity at t=0
    cfo_cont = np.exp(1j * 2.0 * np.pi * cfo_hz * (t / fs))
    # Remove duplicate cfo_hz inside phases above
    phases0 = 2.0 * np.pi * signed_k[:, None] * 15000.0 * rel[None, :]
    wave = np.sum(freqs_grid[nz, None] * np.exp(1j * phases0), axis=0)
    sig[i0:i1] += amp * wave * cfo_cont


def lte_crs_grid(pci: int, nprb: int, sf: int, l: int, port: int = 0) -> tuple[np.ndarray, int]:
    ns = 2 * sf + l // 7
    ls = l % 7
    c_init = (1 << 10) * (7 * (ns + 1) + ls + 1) * (2 * pci + 1) + (2 * pci + 1)
    bits = gold_seq(c_init, 2 * 2 * 110)
    skip = 2 * (110 - nprb)
    b = bits[skip: skip + 4 * nprb]
    crs = ((1.0 - 2.0 * b[0::2]) + 1j * (1.0 - 2.0 * b[1::2])) / math.sqrt(2.0)
    if port == 0:
        v = 0 if ls == 0 else 3
    else:
        v = 3 if ls == 0 else 0
    return crs, (v + pci % 6) % 6


def lte_crc16(bits: np.ndarray) -> np.ndarray:
    crc = 0
    for b in bits:
        msb = (crc >> 15) & 1
        crc = ((crc << 1) & 0xFFFF)
        if msb ^ int(b):
            crc ^= 0x1021
    return np.array([(crc >> (15 - i)) & 1 for i in range(16)], dtype=np.uint8)


def lte_pbch_bits(pci: int, nprb: int, sfn: int, ports: int) -> np.ndarray:
    bw_map = {6: 0, 15: 1, 25: 2, 50: 3, 75: 4, 100: 5}
    bw = bw_map[nprb]
    mib = np.zeros(24, dtype=np.uint8)
    for i in range(3):
        mib[i] = (bw >> (2 - i)) & 1
    mib[3] = 0  # normal PHICH
    mib[4] = 0; mib[5] = 1  # Ng = 1/2
    sfn_top = (sfn >> 2) & 0xFF
    for i in range(8):
        mib[6 + i] = (sfn_top >> (7 - i)) & 1
    crc = lte_crc16(mib)
    if ports == 2:
        crc ^= 1
    c = np.concatenate([mib, crc])
    K = 40
    # Rate-1/3 tail-biting conv encoder (TS 36.212 5.1.3.1: 133, 171, 165)
    reg = list(c[-6:][::-1])
    d = np.zeros((3, K), dtype=np.uint8)
    for k in range(K):
        b = int(c[k])
        state = [b] + reg
        d[0, k] = state[0] ^ state[2] ^ state[3] ^ state[5] ^ state[6]
        d[1, k] = state[0] ^ state[1] ^ state[2] ^ state[3] ^ state[6]
        d[2, k] = state[0] ^ state[1] ^ state[2] ^ state[4] ^ state[6]
        reg = [b] + reg[:-1]
    # Sub-block interleaver (TS 36.212 5.1.4.2.1: C=32, R=2, ND=24; stream 2 has +1 mod 64)
    streams = []
    for s in range(3):
        flat = np.concatenate([np.full(24, -1, dtype=np.int16), d[s].astype(np.int16)])
        out = []
        for k in range(64):
            idx = LTE_CC_PERM[k // 2] + 32 * (k % 2)
            out.append(int(flat[idx]))
        streams.append(out)
    w = streams[0][:] + streams[1][:] + streams[2][:]
    valid = [x for x in w if x >= 0]
    rep = np.array([valid[i % len(valid)] for i in range(1920)], dtype=np.uint8)
    scr = gold_seq(pci, 1920)
    return rep ^ scr


def lte_sss_seq(nid1: int, nid2: int, sf_idx: int) -> np.ndarray:
    q_p = nid1 // 30
    q = (nid1 + q_p * (q_p + 1) // 2) // 30
    m_p = nid1 + q * (q + 1) // 2
    m0 = m_p % 31
    m1 = (m0 + (m_p // 31) + 1) % 31
    xs = [0, 0, 0, 0, 1]
    for i in range(26): xs.append(xs[i + 2] ^ xs[i])
    xc = [0, 0, 0, 0, 1]
    for i in range(26): xc.append(xc[i + 3] ^ xc[i])
    xz = [0, 0, 0, 0, 1]
    for i in range(26): xz.append(xz[i + 4] ^ xz[i + 1] ^ xz[i + 2] ^ xz[i])
    s_t = np.array([1 - 2 * x for x in xs], dtype=np.float64)
    c_t = np.array([1 - 2 * x for x in xc], dtype=np.float64)
    z_t = np.array([1 - 2 * x for x in xz], dtype=np.float64)
    d = np.zeros(62, dtype=np.complex128)
    for n in range(31):
        s0 = s_t[(n + m0) % 31]; s1 = s_t[(n + m1) % 31]
        c0 = c_t[(n + nid2) % 31]; c1 = c_t[(n + nid2 + 3) % 31]
        z0 = z_t[(n + (m0 % 8)) % 31]; z1 = z_t[(n + (m1 % 8)) % 31]
        if sf_idx == 0:
            d[2 * n] = s0 * c0
            d[2 * n + 1] = s1 * c1 * z0
        else:
            d[2 * n] = s1 * c0
            d[2 * n + 1] = s0 * c1 * z1
    return d


def synth_lte_sf0_16m(pci: int, nprb: int, sfn: int, sf0_16m: float, cfo_hz: float,
                      amp: float) -> np.ndarray:
    sig = np.zeros(N_SPAN, dtype=np.complex128)
    n_sc = 12 * nprb
    half = n_sc // 2
    nid2 = pci % 3
    nid1 = pci // 3
    u = [25, 29, 34][nid2]
    # PSS (sym 6)
    gp = np.zeros(n_sc, dtype=np.complex128)
    for n in range(62):
        idx = n if n < 31 else n + 1
        d = np.exp(-1j * np.pi * u * idx * (idx + 1) / 63.0)
        gp[half - 31 + n] = d
    lte_add_sym(sig, FS_16M, sf0_16m, 6, n_sc, gp, cfo_hz, amp)
    # SSS (sym 5)
    gs = np.zeros(n_sc, dtype=np.complex128)
    gs[half - 31: half + 31] = lte_sss_seq(nid1, nid2, 0)
    lte_add_sym(sig, FS_16M, sf0_16m, 5, n_sc, gs, cfo_hz, amp)
    # CRS Port 0 on l=0, 4, 11 (l=7 added jointly with PBCH below)
    for l in (0, 4, 11):
        gc = np.zeros(n_sc, dtype=np.complex128)
        crs, sh = lte_crs_grid(pci, nprb, 0, l, 0)
        for m in range(2 * nprb):
            gc[6 * m + sh] = crs[m]
        lte_add_sym(sig, FS_16M, sf0_16m, l, n_sc, gc, cfo_hz, amp)
    # PBCH (SF 0 sym 7, 8, 9, 10 — first 480 bits = QPSK 240 REs for subframe 0)
    pb_bits = lte_pbch_bits(pci, nprb, sfn, 1)
    qpsk = ((1.0 - 2.0 * pb_bits[0::2]) + 1j * (1.0 - 2.0 * pb_bits[1::2])) / math.sqrt(2.0)
    q_idx = 0
    for l in (7, 8, 9, 10):
        gb = np.zeros(n_sc, dtype=np.complex128)
        if l == 7:
            crs, sh = lte_crs_grid(pci, nprb, 0, l, 0)
            for m in range(2 * nprb):
                gb[6 * m + sh] = crs[m]
        v3 = pci % 3
        for k in range(half - 36, half + 36):
            if l in (7, 8) and ((k % 3) == v3):
                continue
            gb[k] = qpsk[q_idx]
            q_idx += 1
        lte_add_sym(sig, FS_16M, sf0_16m, l, n_sc, gb, cfo_hz, amp)
    return sig


def nr_mseq(tap: int, init: int) -> np.ndarray:
    s = [(init >> i) & 1 for i in range(7)]
    for i in range(120):
        s.append(s[i + tap] ^ s[i])
    return np.array([1 - 2 * b for b in s], dtype=np.int8)


def nr_crc24c(bits: list[int]) -> int:
    crc = 0
    for b in bits:
        msb = (crc >> 23) & 1
        crc = (crc << 1) & 0xFFFFFF
        if msb ^ (b & 1):
            crc ^= 0x1B2B117
    return crc & 0xFFFFFF


def synth_nr_ssb_16m(pci: int, sfn: int, beam: int, half: int, k_ssb: int,
                     c0: int, ss0: int, dmrs_pos: int, ssb_useful_16m: float,
                     nr_off_hz: float, cfo_hz: float, amp: float) -> np.ndarray:
    nid2 = pci % 3
    v = pci % 4
    a = [0] * 32
    for b in range(6): a[1 + b] = (sfn >> (9 - b)) & 1
    a[7] = 0  # 15 kHz
    for b in range(4): a[8 + b] = (k_ssb >> (3 - b)) & 1
    a[12] = 1 if dmrs_pos == 3 else 0
    for b in range(4): a[13 + b] = (c0 >> (3 - b)) & 1
    for b in range(4): a[17 + b] = (ss0 >> (3 - b)) & 1
    a[21] = 1  # notBarred
    for b in range(4): a[24 + b] = (sfn >> (3 - b)) & 1
    a[28] = half & 1
    a[29] = (k_ssb >> 4) & 1
    c = [0] * 56
    sfn_i = 0; oth_i = 14
    for i in range(32):
        if (1 <= i <= 6) or (24 <= i <= 27):
            gi = sfn_i; sfn_i += 1
        elif i == 28:
            gi = 10
        elif i > 28:
            gi = i - 18
        else:
            gi = oth_i; oth_i += 1
        c[PBCH_G[gi]] = a[i]
    sfn23 = (c[PBCH_G[7]] << 1) | c[PBCH_G[8]]
    scr = gold_seq(pci, 29 * sfn23 + 32)
    sc_i = 29 * sfn23
    for i in range(32):
        if i not in (PBCH_G[7], PBCH_G[8], PBCH_G[10]):
            c[i] ^= int(scr[sc_i]); sc_i += 1
    crc = nr_crc24c(c[:32])
    for i in range(24):
        c[32 + i] = (crc >> (23 - i)) & 1
    u = [0] * 512
    for k, pos in enumerate(PBCH_INFO):
        u[pos] = c[k]
    for s in range(9):
        h = 1 << s
        for b in range(0, 512, 2 * h):
            for j in range(h):
                u[b + j] ^= u[b + j + h]
    y_bits = [u[PBCH_SUB[i // 16] * 16 + (i % 16)] for i in range(512)]
    grid = np.zeros((4, 240), dtype=np.complex128)
    px = nr_mseq(4, 0x76)
    for k in range(127):
        grid[0, 56 + k] = float(px[(k + 43 * nid2) % 127])
    sx0 = nr_mseq(4, 1); sx1 = nr_mseq(1, 1)
    m0 = 15 * (pci // 336) + 5 * nid2; m1 = (pci // 3) % 112
    for k in range(127):
        grid[2, 56 + k] = float(sx0[(k + m0) % 127] * sx1[(k + m1) % 127])
    i_hyp = (beam & 3) | ((half & 1) << 2)
    dg = gold_seq((((i_hyp + 1) * (pci // 4 + 1)) << 11) + ((i_hyp + 1) << 6) + v, 400)
    ps = gold_seq(pci, (i_hyp & 3) * 864 + 864)
    dg_i = 0; e = 0; ps_i = (i_hyp & 3) * 864
    for sym in range(3):
        for k in range(240):
            if sym == 1 and 48 <= k < 192:
                continue
            if (k % 4) == v:
                grid[sym + 1, k] = ((1 - 2 * int(dg[dg_i])) + 1j * (1 - 2 * int(dg[dg_i + 1]))) / math.sqrt(2.0)
                dg_i += 2
            else:
                b0 = y_bits[e % 512] ^ int(ps[ps_i]); e += 1; ps_i += 1
                b1 = y_bits[e % 512] ^ int(ps[ps_i]); e += 1; ps_i += 1
                grid[sym + 1, k] = ((1 - 2 * b0) + 1j * (1 - 2 * b1)) / math.sqrt(2.0)
    # Time-domain synthesis (exact continuous phase at 16 MS/s)
    tu = 2048.0 * (FS_16M / FS_30M)
    cp = 144.0 * (FS_16M / FS_30M)
    step = tu + cp
    sig = np.zeros(N_SPAN, dtype=np.complex128)
    k_rel = np.arange(240, dtype=np.float64) - 120.0
    total_off = nr_off_hz + cfo_hz
    ch = np.exp(1j * 0.42)
    for sym in range(4):
        t_use = ssb_useful_16m + sym * step
        i0 = max(0, int(math.floor(t_use - cp)))
        i1 = min(N_SPAN, int(math.ceil(t_use + tu)))
        t = np.arange(i0, i1, dtype=np.float64)
        nz = np.nonzero(grid[sym])[0]
        ph = 2.0 * np.pi * k_rel[nz, None] * 15000.0 * ((t - t_use)[None, :] / FS_16M)
        wave = np.sum(grid[sym, nz, None] * np.exp(1j * ph), axis=0)
        cph = np.exp(1j * 2.0 * np.pi * total_off * (t / FS_16M))
        sig[i0:i1] += amp * ch * wave * cph
    return sig


def synth_lte_sf_40m(pci: int, nprb: int, sf: int, cfo_hz: float, lead_40m: float,
                     mbsfn: bool, nr_overlap_hz: float | None, rng: np.random.Generator) -> np.ndarray:
    sig = np.zeros(N_SPAN, dtype=np.complex128)
    n_sc = 12 * nprb
    half = n_sc // 2
    amp = 2.8
    # PCFICH CFI=2 on sym 0
    g0 = np.zeros(n_sc, dtype=np.complex128)
    k_bar = 6 * (pci % (2 * nprb))
    cw = 0xB6DB6DB6
    pc_bits = gold_seq((((sf + 1) * (2 * pci + 1)) << 9) + pci, 32)
    v3 = pci % 3
    q_i = 0
    for i in range(4):
        ki = (k_bar + ((i * nprb) // 2) * 6) % n_sc
        for d in range(6):
            if (d % 3) != v3:
                b0 = ((cw >> (31 - 2 * q_i)) & 1) ^ int(pc_bits[2 * q_i])
                b1 = ((cw >> (31 - (2 * q_i + 1))) & 1) ^ int(pc_bits[2 * q_i + 1])
                g0[ki + d] = ((1 - 2 * b0) + 1j * (1 - 2 * b1)) / math.sqrt(2.0)
                q_i += 1
    crs0, sh0 = lte_crs_grid(pci, nprb, sf, 0, 0)
    for m in range(2 * nprb):
        g0[6 * m + sh0] = crs0[m]
    lte_add_sym(sig, FS_40M, lead_40m, 0, n_sc, g0, cfo_hz, amp)
    c_sc = (n_sc // 2) + int(round((nr_overlap_hz or 0.0) / 15000.0))
    nr_lo = max(0, c_sc - 120); nr_hi = min(n_sc, c_sc + 120)
    for l in range(1, 14):
        gl = np.zeros(n_sc, dtype=np.complex128)
        if l >= 2:
            if nr_overlap_hz is not None:
                # Inject NR PDSCH QPSK energy inside overlap PRBs (+6 dB above outer)
                vals_out = ((rng.integers(0, 2, n_sc) * 2 - 1) + 1j * (rng.integers(0, 2, n_sc) * 2 - 1)) * 0.30
                gl[:] = vals_out
                vals_in = ((rng.integers(0, 2, nr_hi - nr_lo) * 2 - 1) + 1j * (rng.integers(0, 2, nr_hi - nr_lo) * 2 - 1)) * 0.85
                gl[nr_lo:nr_hi] = vals_in
            elif not mbsfn:
                gl[:] = ((rng.integers(0, 2, n_sc) * 2 - 1) + 1j * (rng.integers(0, 2, n_sc) * 2 - 1)) * 0.30
        if (not mbsfn) and (l in (4, 7, 11)):
            crs, sh = lte_crs_grid(pci, nprb, sf, l, 0)
            for m in range(2 * nprb):
                gl[6 * m + sh] = crs[m]
        lte_add_sym(sig, FS_40M, lead_40m, l, n_sc, gl, cfo_hz, amp)
    noise_sd = 1.2
    sig += noise_sd * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
    return sig


def run_cli(exe: str, args: list[str]) -> dict:
    res = subprocess.run([exe] + args, capture_output=True, text=True, check=True)
    return json.loads(res.stdout.strip())


def nr_ssb_offset_16m(beam: int) -> float:
    sym_abs = [2, 8, 16, 22][beam & 3]
    slot = sym_abs // 14
    l = sym_abs % 14
    off_30m = slot * 30720 + (2208 + (l - 1) * 2192 if l < 7 else 17568 + (l - 8) * 2192) + 144
    return off_30m * (FS_16M / FS_30M)


def main() -> int:
    exe = sys.argv[1] if len(sys.argv) > 1 else "./build/nodss_verify"
    rng = np.random.default_rng(20261228)
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        # TEST 1: Joint single-capture 16 MS/s LTE SF0 + NR SF1 beam 2 (+450 kHz)
        lte_sf0 = 1200.0
        dt_us = 0.40
        nr_off = 450_000.0
        f_khz = 2_120_000
        lte_cfo = -1100.0
        nr_cfo = lte_cfo + (0.02e-6 * f_khz * 1000.0)
        ssb_pos = lte_sf0 + nr_ssb_offset_16m(2) + dt_us * 16.0
        lte_iq = synth_lte_sf0_16m(415, 100, 312, lte_sf0, lte_cfo, 0.85)
        nr_iq = synth_nr_ssb_16m(156, 312, 2, 0, 6, 7, 11, 2, ssb_pos, nr_off, nr_cfo, 1.35)
        comb = lte_iq + nr_iq + 0.9 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
        p1 = tdir / "coex16.bin"
        pack_iq10(comb, p1)
        d1 = run_cli(exe, ["--coexist16", str(p1), str(f_khz), str(nr_off)])
        print(f"[TEST 1] joint_16m: lte(pci={d1['lte']['pci']},sfn={d1['lte']['sfn']},mib={d1['lte']['mib']}) "
              f"nr(pci={d1['nr']['pci']},beam={d1['nr']['beam']},sfn={d1['nr']['sfn']},ss0={d1['nr']['ss0']},"
              f"sym={d1['nr']['ss0_sym']},mib={d1['nr']['mib']},evm={d1['nr']['pbch_evm_pct']}%,sinr={d1['nr']['sinr_db']}dB) "
              f"d_us={d1['coex']['d_frame_us']} d_ppm={d1['coex']['d_cfo_ppm']} dss={d1['coex']['dss']}")
        assert d1["lte"]["mib"] and d1["lte"]["pci"] == 415 and d1["lte"]["sfn"] == 312
        assert d1["nr"]["mib"] and d1["nr"]["pci"] == 156 and d1["nr"]["beam"] == 2
        assert d1["nr"]["sfn"] == 312 and d1["nr"]["k_ssb"] == 6 and d1["nr"]["c0"] == 7
        assert d1["nr"]["ss0"] == 11 and d1["nr"]["ss0_sym"] == 2
        assert d1["nr"]["slot_a"] == 2 and d1["nr"]["slot_b"] == 3
        assert abs(d1["coex"]["d_frame_us"] - dt_us) <= 0.35, d1["coex"]
        assert abs(d1["coex"]["d_cfo_ppm"] - 0.02) <= 0.10, d1["coex"]
        assert d1["coex"]["shared_clk"] and d1["coex"]["aligned"] and d1["coex"]["dss"]
        # Both waveform clocks line up, while the verified frame identities differ.
        for sfn, half in ((313, 0), (312, 1), (999, 1)):
            mismatched = synth_nr_ssb_16m(156, sfn, 2, half, 6, 7, 11, 2,
                                           ssb_pos, nr_off, nr_cfo, 1.35)
            pack_iq10(lte_iq + mismatched, p1)
            report = run_cli(exe, ["--coexist16", str(p1), str(f_khz), str(nr_off)])["coex"]
            assert report["both_mib"] and report["timing_freq_compatible"] and not report["dss"], report

        # TEST 2: 5G NR VSA EVM & SINR calibration sweep (30, 22, 15 dB)
        evms = []
        for snr_db in (30.0, 22.0, 15.0):
            amp = 1.6
            # Per-subcarrier SNR at 16 MS/s -> 127 active tones in 240-tone band
            # Time-domain signal variance per active tone ≈ amp^2; total noise variance = amp^2 * 10^(-snr/10) * (16e6 / 15e3)
            sig_t = synth_nr_ssb_16m(156, 312, 2, 0, 6, 7, 11, 2, 19000.0, nr_off, 250.0, amp)
            noise_var = (amp * amp) * (FS_16M / 15000.0) * (10.0 ** (-snr_db / 10.0))
            nsd = math.sqrt(noise_var / 2.0)
            noisy = sig_t + nsd * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
            px = tdir / f"nr_{int(snr_db)}.bin"
            pack_iq10(noisy, px)
            dx = run_cli(exe, ["--coexist16", str(px), str(f_khz), str(nr_off)])
            exp_evm = 100.0 * (10.0 ** (-snr_db / 20.0))
            print(f"[TEST 2] nr_vsa snr={snr_db:.0f}dB: mib={dx['nr']['mib']} "
                  f"evm={dx['nr']['pbch_evm_pct']:.2f}%(exp {exp_evm:.2f}%) sinr={dx['nr']['sinr_db']:.2f}dB")
            assert dx["nr"]["mib"]
            assert abs(dx["nr"]["pbch_evm_pct"] - exp_evm) <= 4.0, (dx["nr"], exp_evm)
            assert abs(dx["nr"]["sinr_db"] - snr_db) <= 3.5, (dx["nr"], snr_db)
            evms.append(dx["nr"]["pbch_evm_pct"])
        assert evms[0] < evms[1] < evms[2]

        # TEST 3: 10-subframe 40 MS/s Rel-16 MBSFN CRS-blanking sweep
        mask = 0
        mbsfn_truth = {1, 2, 3, 7}
        nr_loaded = {2, 3}
        for sf in range(10):
            is_m = sf in mbsfn_truth
            ov = nr_off if sf in nr_loaded else None
            sf_iq = synth_lte_sf_40m(415, 100, sf, -800.0, 2000.0, is_m, ov, rng)
            ps = tdir / f"sf_{sf}.bin"
            pack_iq10(sf_iq, ps)
            ds = run_cli(exe, ["--sf40", str(ps), str(sf), "415", "100", "1", "-800.0", "2000.0", str(nr_off)])
            e = ds["mbsfn"]["sfs"][sf]
            print(f"[TEST 3] sf={sf} truth={is_m} det={e['mbsfn']} drop={e['drop_db']:.2f}dB "
                  f"s0={e['s0_db']:.1f} sd={e['sd_db']:.1f} nr_ex={e['nr_ex_db']:.2f}dB cfi={e['cfi']}")
            assert e["ok"] and e["mbsfn"] == is_m, e
            if is_m:
                mask |= (1 << sf)
                assert e["drop_db"] >= 10.0, e
            else:
                assert abs(e["drop_db"]) <= 2.0, e
            if sf in nr_loaded:
                assert e["nr_ex_db"] >= 3.0, e
        assert mask == 0b0010001110, bin(mask)

        # TEST 4: Null & adversarial controls
        # 4a: pure AWGN
        pn = tdir / "noise.bin"
        pack_iq10(15.0 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN)), pn)
        dn = run_cli(exe, ["--coexist16", str(pn), str(f_khz), str(nr_off)])
        assert not dn["lte"]["ok"] and not dn["nr"]["ok"], dn
        assert dn["coex"]["d_cfo_hz"] is None and dn["coex"]["d_frame_us"] is None, dn
        assert dn["lte"]["pci"] is None and dn["nr"]["pbch_evm_pct"] is None, dn
        # 4b: LTE-only
        pl = tdir / "lte_only.bin"
        pack_iq10(lte_iq + 0.8 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN)), pl)
        dl = run_cli(exe, ["--coexist16", str(pl), str(f_khz), str(nr_off)])
        assert dl["lte"]["mib"] and not dl["nr"]["ok"], dl
        assert dl["coex"]["sfn_delta"] is None and dl["coex"]["half_match"] is None, dl
        # 4c: Async NR (+1250 us, +3.5 ppm)
        nr_cfo_bad = lte_cfo + (3.5e-6 * f_khz * 1000.0)
        ssb_bad = lte_sf0 + nr_ssb_offset_16m(1) + 1250.0 * 16.0
        nr_bad = synth_nr_ssb_16m(156, 312, 1, 0, 6, 7, 11, 2, ssb_bad, nr_off, nr_cfo_bad, 1.35)
        pa = tdir / "async.bin"
        pack_iq10(lte_iq + nr_bad + 0.8 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN)), pa)
        da = run_cli(exe, ["--coexist16", str(pa), str(f_khz), str(nr_off)])
        print(f"[TEST 4c] async: d_us={da['coex']['d_frame_us']} d_ppm={da['coex']['d_cfo_ppm']} "
              f"shared_clk={da['coex']['shared_clk']} aligned={da['coex']['aligned']}")
        assert da["coex"]["both_mib"] and not da["coex"]["shared_clk"] and not da["coex"]["aligned"]
        # 4d: FDD control SF 5 with degraded data CRS -> must NOT be classified MBSFN
        sf5_bad = synth_lte_sf_40m(415, 100, 5, -800.0, 2000.0, True, None, rng)
        p5 = tdir / "sf5_bad.bin"
        pack_iq10(sf5_bad, p5)
        d5 = run_cli(exe, ["--sf40", str(p5), "5", "415", "100", "1", "-800.0", "2000.0", str(nr_off)])
        e5 = d5["mbsfn"]["sfs"][5]
        print(f"[TEST 4d] fdd_ctrl_sf5: ctrl={e5['ctrl']} mbsfn={e5['mbsfn']} drop={e5['drop_db']:.2f}dB")
        assert e5["ctrl"] and not e5["mbsfn"] and e5["drop_db"] >= 10.0

        # TEST 5: Dispersive multipath + non-zero LO residual CFO audit (PCI=156, SFN=644)
        for cfo in (378.0, 1116.5):
            for tau_us in (0.0, 0.8, 1.8, 2.8):
                lte_m = synth_lte_sf0_16m(156, 100, 644, lte_sf0, cfo, 0.85)
                ssb_m = lte_sf0 + nr_ssb_offset_16m(2)
                nr_m = synth_nr_ssb_16m(156, 644, 2, 0, 6, 7, 11, 2, ssb_m, nr_off, cfo, 1.35)
                mp = lte_m + nr_m
                if tau_us > 0.0:
                    d_samp = int(round(tau_us * 16.0))
                    mp = mp + 0.75 * np.exp(1j * 1.4) * np.roll(mp, d_samp)
                mp += 0.9 * (rng.standard_normal(N_SPAN) + 1j * rng.standard_normal(N_SPAN))
                pm = tdir / f"mp_{int(cfo)}_{int(tau_us * 10)}.bin"
                pack_iq10(mp, pm)
                dm = run_cli(exe, ["--coexist16", str(pm), str(f_khz), str(nr_off)])
                print(f"[TEST 5] cfo={cfo:.1f} tau={tau_us:.1f}us: lte={dm['lte']['cfo_hz']:.1f} "
                      f"nr={dm['nr']['cfo_hz']:.1f} d_cfo={dm['coex']['d_cfo_hz']:+.1f} "
                      f"shared={dm['coex']['shared_clk']} dss={dm['coex']['dss']}")
                assert dm["coex"]["both_mib"], dm
                assert dm["lte"]["pci"] == 156 and dm["lte"]["sfn"] == 644, dm["lte"]
                assert abs(dm["lte"]["cfo_hz"] - cfo) <= 35.0, (cfo, tau_us, dm["lte"])
                assert abs(dm["nr"]["cfo_hz"] - cfo) <= 35.0, (cfo, tau_us, dm["nr"])
                assert abs(dm["coex"]["d_cfo_hz"]) <= 40.0, (cfo, tau_us, dm["coex"])
                assert abs(dm["nr"]["dmrs_cfo_res_hz"]) <= 40.0, (cfo, tau_us, dm["nr"])
                assert dm["coex"]["shared_clk"] and dm["coex"]["dss"], dm["coex"]

    print("ALL NODSS INDEPENDENT 3GPP TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
