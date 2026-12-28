/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS v1.0.0: 5G NR 15 kHz FR1 SS/PBCH detector, Polar MIB decoder & VSA
 * (TS 38.211 / 38.212 / 38.213 Rel-16). Zero heap, 0 B static .bss. */
#include "nodss.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define ND_TWO_PI  6.28318530717958647692f
#define ND_SQRT1_2 0.70710678118654752440f
#define ND_DEC_6   6
#define ND_PSS_LEN 177
#define ND_DFT_N   533

static const uint8_t g_pbch_g[32] = {
	16, 23, 18, 17, 8, 30, 10, 6, 24, 7, 0, 5, 3, 2, 1, 4,
	9, 11, 12, 13, 14, 15, 19, 20, 21, 22, 25, 26, 27, 28, 29, 31,
};

static const uint8_t g_pbch_sub[32] = {
	0, 1, 2, 4, 3, 5, 6, 7, 8, 16, 9, 17, 10, 18, 11, 19,
	12, 20, 13, 21, 14, 22, 15, 23, 24, 25, 26, 28, 27, 29, 30, 31,
};

static const uint16_t g_pbch_info[NODSS_NR_PBCH_K] = {
	247, 447, 253, 254, 463, 255, 469, 367, 470, 479, 375, 379, 381, 471, 382, 383,
	473, 483, 415, 431, 474, 439, 475, 485, 441, 476, 443, 477, 486, 489, 444, 445,
	446, 478, 487, 490, 491, 492, 493, 494, 495, 497, 498, 499, 500, 501, 502, 503,
	504, 505, 506, 507, 508, 509, 510, 511,
};

static void nr_mseq(int8_t x[127], int tap, unsigned init)
{
	uint8_t s[127];
	for (int i = 0; i < 7; i++) s[i] = (uint8_t)((init >> i) & 1U);
	for (int i = 0; i < 120; i++) s[i + 7] = (uint8_t)(s[i + tap] ^ s[i]);
	for (int i = 0; i < 127; i++) x[i] = (int8_t)(1 - 2 * s[i]);
}

static void nr_gold_adv(uint32_t *x1, uint32_t *x2, int steps)
{
	for (int i = 0; i < steps; i++) (void)novsa_gold_bit(x1, x2);
}

static uint32_t nr_crc24c(const uint8_t *bits, int len)
{
	uint32_t crc = 0U;
	for (int i = 0; i < len; i++) {
		const uint32_t msb = (crc >> 23) & 1U;
		crc = (crc << 1) & 0xFFFFFFU;
		if (msb ^ (uint32_t)(bits[i] & 1U)) crc ^= 0x1B2B117U;
	}
	return crc & 0xFFFFFFU;
}

static unsigned bits_to_u32(const uint8_t *a, int n)
{
	unsigned v = 0U;
	for (int i = 0; i < n; i++) v = (v << 1) | (unsigned)(a[i] & 1U);
	return v;
}

void nodss_ss0_rel16_map(int ss0, int ssb_idx, uint8_t *ctrl_sym_out,
			 uint8_t *slot_a_out, uint8_t *slot_b_out)
{
	/* TS 38.213 v16.12.0 Table 13-11 (Case A, FR1 15 kHz, Pattern 1). */
	static const uint8_t o_x2[16] = {
		0, 0, 5, 5, 10, 10, 0, 5, 0, 5, 10, 0, 5, 10, 0, 5,
	};
	static const uint8_t m_x2[16] = {
		2, 1, 2, 1, 2, 1, 1, 1, 4, 4, 4, 2, 2, 2, 4, 4,
	};
	static const uint8_t fsym[16] = {
		0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 2, 2, 2, 2, 2,
	};
	const int idx = ss0 & 15;
	const int n0 = (((int)o_x2[idx] + ssb_idx * (int)m_x2[idx]) / 2) % 20;
	if (ctrl_sym_out) *ctrl_sym_out = fsym[idx];
	if (slot_a_out) *slot_a_out = (uint8_t)(n0 % 10);
	if (slot_b_out) *slot_b_out = (uint8_t)((n0 + 1) % 10);
}

static void nr_pss_build_ref_one(const int8_t pss_x0[127], int r, float *p)
{
	const int nfft = 1024;
	const float ratio = 9.0f / 1600.0f;
	memset(p, 0, (size_t)(2 * nfft) * sizeof(float));
	for (int k = 0; k < NODSS_NR_PSS_TONES; k++) {
		const float s = (float)pss_x0[(k + 43 * r) % 127];
		const int m = k - 64;
		const float x = 0.5f * ND_TWO_PI * (float)m * 15000.0f / (float)NODSS_FS_16M;
		float h = 1.0f;
		if (fabsf(x) >= 1e-6f) {
			h = sinf(x * (float)ND_DEC_6) / ((float)ND_DEC_6 * sinf(x));
			h *= h;
		}
		const float amp = s * h;
		const float w = ND_TWO_PI * (float)m * ratio;
		const float cw = cosf(w), sw = sinf(w);
		float pr = 1.0f, pi = 0.0f;
		for (int t = 0; t < ND_PSS_LEN; t++) {
			p[2 * t] += amp * pr;
			p[2 * t + 1] += amp * pi;
			const float tmp = pr * cw - pi * sw;
			pi = pr * sw + pi * cw;
			pr = tmp;
		}
	}
	float e = 0.0f;
	for (int t = 0; t < ND_PSS_LEN; t++) e += p[2 * t] * p[2 * t] + p[2 * t + 1] * p[2 * t + 1];
	const float inv = (e > 0.0f) ? (1.0f / sqrtf(e)) : 1.0f;
	for (int t = 0; t < ND_PSS_LEN; t++) {
		p[2 * t] *= inv;
		p[2 * t + 1] *= inv;
	}
	novsa_fft_radix2(p, nfft, -1);
}

void nodss_ws_init(nodss_ws_t *ws)
{
	if (!ws) return;
	novsa_ws_init(&ws->lte_ws);
	nr_mseq(ws->nr_pss_x0, 4, 0x76U);
	nr_mseq(ws->nr_sss_x0, 4, 1U);
	nr_mseq(ws->nr_sss_x1, 1, 1U);
	for (int r = 0; r < 3; r++) {
		nr_pss_build_ref_one(ws->nr_pss_x0, r, ws->nr_pss_ref + r * 2048);
	}
	ws->ready = true;
}

static int ssb_mix_decim(const uint32_t *words, int n, int from, int d, float hz,
			 float *out, int max_out)
{
	const int taps = 2 * d - 1;
	float cr[2 * ND_DEC_6], ci[2 * ND_DEC_6];
	if (from < 0 || from >= n || d < 1 || d > ND_DEC_6) return 0;
	int32_t si = 0, sq = 0;
	for (int k = from; k < n; k++) {
		si += (int32_t)(words[k] << 12) >> 22;
		sq += (int32_t)(words[k] << 22) >> 22;
	}
	const float mi = (float)si / (float)(n - from);
	const float mq = (float)sq / (float)(n - from);
	const float w = -ND_TWO_PI * hz / (float)NODSS_FS_16M;
	for (int t = 0; t < taps; t++) {
		const float g = (float)(t < d ? t + 1 : taps - t) / (float)(d * d);
		cr[t] = g * cosf(w * (float)(t - d + 1));
		ci[t] = g * sinf(w * (float)(t - d + 1));
	}
	const float sr = cosf(w * (float)d), sn = sinf(w * (float)d);
	float pr = 1.0f, pi = 0.0f;
	int cnt = 0;
	for (int b = from; cnt < max_out && b + taps <= n; b += d, cnt++) {
		float re = 0.0f, im = 0.0f;
		for (int t = 0; t < taps; t++) {
			const float ii = (float)((int32_t)(words[b + t] << 12) >> 22) - mi;
			const float qq = (float)((int32_t)(words[b + t] << 22) >> 22) - mq;
			re += ii * cr[t] - qq * ci[t];
			im += ii * ci[t] + qq * cr[t];
		}
		out[2 * cnt] = re * pr - im * pi;
		out[2 * cnt + 1] = re * pi + im * pr;
		const float tmp = pr * sr - pi * sn;
		pi = pr * sn + pi * sr;
		pr = tmp;
	}
	return cnt;
}

static void ssb_dft(const float *x, float t0, int first_tone, int count, float *y)
{
	const float sym_len = 1600.0f / 3.0f;
	const int s = (int)floorf(t0);
	for (int k = 0; k < count; k++) {
		const float w = -ND_TWO_PI * (float)(first_tone + k) / sym_len;
		const float a = w * ((float)s - t0);
		const float c = cosf(w), sn = sinf(w);
		float pr = cosf(a), pi = sinf(a), re = 0.0f, im = 0.0f;
		for (int j = 0; j < ND_DFT_N; j++) {
			const float xr = x[2 * (s + j)];
			const float xi = x[2 * (s + j) + 1];
			re += xr * pr - xi * pi;
			im += xr * pi + xi * pr;
			const float t = pr * c - pi * sn;
			pi = pr * sn + pi * c;
			pr = t;
		}
		y[2 * k] = re;
		y[2 * k + 1] = im;
	}
}

static void pss_block_energies(const float *prod, int m, int lags, float *inv_e)
{
	float total_e = 0.0f, win_e = 0.0f;
	for (int i = 0; i < m; i++) {
		total_e += prod[2 * i] * prod[2 * i] + prod[2 * i + 1] * prod[2 * i + 1];
	}
	const float quiet = 1e-5f * total_e + 1e-6f;
	for (int i = 0; i < ND_PSS_LEN - 1; i++) {
		win_e += prod[2 * i] * prod[2 * i] + prod[2 * i + 1] * prod[2 * i + 1];
	}
	for (int l = 0; l < lags; l++) {
		const int ai = l + ND_PSS_LEN - 1;
		win_e += prod[2 * ai] * prod[2 * ai] + prod[2 * ai + 1] * prod[2 * ai + 1];
		inv_e[l] = (win_e > quiet) ? (1.0f / win_e) : 0.0f;
		win_e -= prod[2 * l] * prod[2 * l] + prod[2 * l + 1] * prod[2 * l + 1];
	}
}

static void pss_corr_block(const float *xc, const float *ref_fft, const float *inv_e,
			   int lags, int from, int shift, float hz_bin, float *prod,
			   float *bm, float *bcfo, int *bpos, int nid2, int *bnid2)
{
	const int nfft = 1024;
	for (int k = 0; k < nfft; k++) {
		const float *q = ref_fft + 2 * ((k - shift) & (nfft - 1));
		const float xr = xc[2 * k], xi = xc[2 * k + 1];
		prod[2 * k] = xr * q[0] + xi * q[1];
		prod[2 * k + 1] = xi * q[0] - xr * q[1];
	}
	novsa_fft_radix2(prod, nfft, 1);
	for (int l = 0; l < lags; l++) {
		const float v = (prod[2 * l] * prod[2 * l] + prod[2 * l + 1] * prod[2 * l + 1]) * inv_e[l];
		if (v > *bm) {
			*bm = v;
			*bnid2 = nid2;
			*bcfo = (float)shift * hz_bin;
			*bpos = from + l * ND_DEC_6 + (ND_DEC_6 - 1);
		}
	}
}

static void pss_search_16m(const uint32_t *words, int n, float off_hz, nodss_ws_t *ws,
			   int *nid2_out, int *pos_out, float *cfo_out, float *met_out)
{
	const int nfft = 1024, step_lags = nfft - ND_PSS_LEN;
	const float hz_bin = ((float)NODSS_FS_16M / (float)ND_DEC_6) / (float)nfft;
	float *xc = ws->nr_search_work;
	float *prod = xc + 2 * nfft;
	float *inv_e = xc + 4 * nfft;
	float bm = 0.0f, bcfo = 0.0f;
	int bpos = 0, bnid2 = 0;
	for (int from = 0; from + 200 * ND_DEC_6 < n; from += step_lags * ND_DEC_6) {
		const int m = ssb_mix_decim(words, n, from, ND_DEC_6, off_hz, prod, nfft);
		if (m < ND_PSS_LEN) break;
		if (m < nfft) memset(prod + 2 * m, 0, (size_t)(2 * (nfft - m)) * sizeof(float));
		const int lags = m - ND_PSS_LEN + 1;
		pss_block_energies(prod, m, lags, inv_e);
		memcpy(xc, prod, (size_t)(2 * nfft) * sizeof(float));
		novsa_fft_radix2(xc, nfft, -1);
		for (int r = 0; r < 3; r++) {
			const float *ref = ws->nr_pss_ref + r * 2048;
			for (int s = -4; s <= 4; s++) {
				pss_corr_block(xc, ref, inv_e, lags, from, s * 3, hz_bin,
					       prod, &bm, &bcfo, &bpos, r, &bnid2);
			}
		}
	}
	*nid2_out = bnid2;
	*pos_out = bpos;
	*cfo_out = off_hz + bcfo;
	*met_out = bm;
}

static void pss_corr_single(const int8_t pss_x0[127], const float *x, int m, int nid2,
			    float cfo_hz, float *ref_r, float *ref_i,
			    float *best_met, float *best_pos)
{
	const float fs = (float)NODSS_FS_16M / (float)ND_DEC_6;
	memset(ref_r, 0, ND_PSS_LEN * sizeof(float));
	memset(ref_i, 0, ND_PSS_LEN * sizeof(float));
	for (int k = 0; k < NODSS_NR_PSS_TONES; k++) {
		const float s = (float)pss_x0[(k + 43 * nid2) % 127];
		const float w = ND_TWO_PI * ((float)(k - 64) * 15000.0f + cfo_hz) / fs;
		const float cw = cosf(w), sw = sinf(w);
		float pr = 1.0f, pi = 0.0f;
		for (int t = 0; t < ND_PSS_LEN; t++) {
			ref_r[t] += s * pr;
			ref_i[t] += s * pi;
			const float tmp = pr * cw - pi * sw;
			pi = pr * sw + pi * cw;
			pr = tmp;
		}
	}
	float ref_e = 0.0f;
	for (int t = 0; t < ND_PSS_LEN; t++) ref_e += ref_r[t] * ref_r[t] + ref_i[t] * ref_i[t];
	float bm = 0.0f, prev_m = 0.0f, next_m = 0.0f;
	int bp = 0;
	for (int pos = 0; pos + ND_PSS_LEN <= m; pos++) {
		float cr = 0.0f, ci = 0.0f, xe = 0.0f;
		for (int t = 0; t < ND_PSS_LEN; t++) {
			const float xr = x[2 * (pos + t)], xi = x[2 * (pos + t) + 1];
			cr += xr * ref_r[t] + xi * ref_i[t];
			ci += xi * ref_r[t] - xr * ref_i[t];
			xe += xr * xr + xi * xi;
		}
		const float met = (cr * cr + ci * ci) / (ref_e * xe + 1e-6f);
		if (met > bm) { bm = met; bp = pos; }
	}
	if (bp > 0 && bp + 1 + ND_PSS_LEN <= m) {
		float cr0 = 0.0f, ci0 = 0.0f, xe0 = 0.0f, cr2 = 0.0f, ci2 = 0.0f, xe2 = 0.0f;
		for (int t = 0; t < ND_PSS_LEN; t++) {
			const float x0r = x[2 * (bp - 1 + t)], x0i = x[2 * (bp - 1 + t) + 1];
			const float x2r = x[2 * (bp + 1 + t)], x2i = x[2 * (bp + 1 + t) + 1];
			cr0 += x0r * ref_r[t] + x0i * ref_i[t]; ci0 += x0i * ref_r[t] - x0r * ref_i[t];
			xe0 += x0r * x0r + x0i * x0i;
			cr2 += x2r * ref_r[t] + x2i * ref_i[t]; ci2 += x2i * ref_r[t] - x2r * ref_i[t];
			xe2 += x2r * x2r + x2i * x2i;
		}
		prev_m = (cr0 * cr0 + ci0 * ci0) / (ref_e * xe0 + 1e-6f);
		next_m = (cr2 * cr2 + ci2 * ci2) / (ref_e * xe2 + 1e-6f);
	}
	const float den = prev_m - 2.0f * bm + next_m;
	const float sub = (fabsf(den) > 1e-6f) ? (0.5f * (prev_m - next_m) / den) : 0.0f;
	*best_met = bm;
	*best_pos = (float)bp + ((sub > -0.6f && sub < 0.6f) ? sub : 0.0f);
}

static void pbch_polar_step(int idx, float *llr, uint8_t *psum)
{
	int first_d = 9;
	if (idx > 0) {
		first_d = 0;
		for (int b = 0; b < 9 && (((idx >> b) & 1) == 0); b++) first_d++;
		first_d++;
	}
	for (int d = first_d; d >= 1; d--) {
		const int len = 1 << (d - 1);
		const float *in = llr + (1 << d);
		float *o = llr + len;
		if (((idx >> (d - 1)) & 1) == 0) {
			for (int i = 0; i < len; i++) {
				const float a = in[i], b = in[i + len];
				const float m = fabsf(a) < fabsf(b) ? fabsf(a) : fabsf(b);
				o[i] = ((a < 0.0f) != (b < 0.0f)) ? -m : m;
			}
		} else {
			const uint8_t *ps = psum + (1 << d);
			for (int i = 0; i < len; i++) {
				o[i] = ps[i] ? (in[i + len] - in[i]) : (in[i + len] + in[i]);
			}
		}
	}
}

static void pbch_polar_sc(const float *llr_root, uint8_t u_out[NODSS_NR_PBCH_K],
			  float *llr, uint8_t *psum, uint8_t *is_info)
{
	memset(is_info, 0, NODSS_NR_POLAR_N);
	for (int k = 0; k < NODSS_NR_PBCH_K; k++) is_info[g_pbch_info[k]] = 1U;
	memset(psum, 0, 2 * NODSS_NR_POLAR_N);
	memcpy(llr + NODSS_NR_POLAR_N, llr_root, NODSS_NR_POLAR_N * sizeof(float));
	for (int idx = 0; idx < NODSS_NR_POLAR_N; idx++) {
		pbch_polar_step(idx, llr, psum);
		const uint8_t bit = (is_info[idx] && llr[1] < 0.0f) ? 1U : 0U;
		if (is_info[idx]) {
			for (int k = 0; k < NODSS_NR_PBCH_K; k++) {
				if (g_pbch_info[k] == (uint16_t)idx) { u_out[k] = bit; break; }
			}
		}
		psum[1] = bit;
		int d = 1;
		for (; d <= 9; d++) {
			if (((idx >> (d - 1)) & 1) == 0) break;
			const int len = 1 << (d - 1);
			uint8_t *par = psum + (1 << d);
			const uint8_t *lft = psum + len;
			for (int i = 0; i < len; i++) {
				const uint8_t rr = lft[i];
				par[i] = (uint8_t)(par[i] ^ rr);
				par[i + len] = rr;
			}
		}
		if (d <= 9) memcpy(psum + (1 << d), psum + (1 << (d - 1)), (size_t)(1 << (d - 1)));
	}
}

static bool pbch_unpack_mib(uint8_t c[NODSS_NR_PBCH_K], int half_exp, nodss_nr_vsa_t *out)
{
	if (nr_crc24c(c, 32) != bits_to_u32(c + 32, 24)) return false;
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)out->pci, &x1, &x2);
	const unsigned sfn_23 = ((unsigned)c[g_pbch_g[7]] << 1) | (unsigned)c[g_pbch_g[8]];
	nr_gold_adv(&x1, &x2, (int)(29U * sfn_23));
	for (int i = 0; i < 32; i++) {
		if (i != g_pbch_g[7] && i != g_pbch_g[8] && i != g_pbch_g[10]) {
			c[i] ^= novsa_gold_bit(&x1, &x2);
		}
	}
	uint8_t a[32];
	for (int i = 0, sfn = 0, other = 14; i < 32; i++) {
		const int gi = ((i >= 1 && i <= 6) || (i >= 24 && i <= 27))
				       ? sfn++
				       : (i == 28 ? 10 : (i > 28 ? i - 18 : other++));
		a[i] = c[g_pbch_g[gi]];
	}
	if (a[0] != 0 || (half_exp >= 0 && (int)a[28] != half_exp)) return false;
	out->sfn = (int)((bits_to_u32(a + 1, 6) << 4) | bits_to_u32(a + 24, 4));
	out->scs_common = a[7] ? 30 : 15;
	out->k_ssb = (int)(((unsigned)a[29] << 4) | bits_to_u32(a + 8, 4));
	out->dmrs_pos = a[12] ? 3 : 2;
	out->coreset0 = (int)bits_to_u32(a + 13, 4);
	out->ss0 = (int)bits_to_u32(a + 17, 4);
	out->barred = (a[21] == 0);
	out->half_frame = (int)a[28];
	return true;
}

static void dmrs_interp(const float *hr, const float *hi, const uint8_t *valid,
			int v, int k, float *er, float *ei)
{
	int lp = -1, rp = -1;
	for (int p = k / 4; p >= 0; p--) {
		if (4 * p + v <= k && valid[p]) { lp = p; break; }
	}
	for (int p = (k / 4); p < 60; p++) {
		if (4 * p + v >= k && valid[p]) { rp = p; break; }
	}
	if (lp >= 0 && rp >= 0 && lp != rp && (rp - lp) <= 3) {
		const float w = (float)(k - (4 * lp + v)) / (float)(4 * (rp - lp));
		*er = hr[lp] * (1.0f - w) + hr[rp] * w;
		*ei = hi[lp] * (1.0f - w) + hi[rp] * w;
	} else if (lp >= 0) {
		*er = hr[lp]; *ei = hi[lp];
	} else if (rp >= 0) {
		*er = hr[rp]; *ei = hi[rp];
	} else {
		*er = 0.0f; *ei = 0.0f;
	}
}

static void compute_pbch_vsa(const nodss_ws_t *ws, int n_re, float h_pow, float d_diff,
			     int n_diff, nodss_nr_vsa_t *out)
{
	out->ss_rsrp_db = 10.0f * log10f(h_pow / ((float)ND_DFT_N * (float)ND_DFT_N * 262144.0f) + 1e-12f);
	const float sig_n = (n_diff > 0) ? (0.5f * d_diff / (float)n_diff) : (h_pow * 1e-4f);
	const float snr_lin = fmaxf((h_pow - sig_n) / fmaxf(sig_n, 1e-9f), 1e-4f);
	out->ss_sinr_db = 10.0f * log10f(snr_lin);
	float psum = 0.0f;
	for (int i = 0; i < n_re; i++) {
		psum += ws->nr_pbch_zr[i] * ws->nr_pbch_zr[i] + ws->nr_pbch_zi[i] * ws->nr_pbch_zi[i];
	}
	const float rms = (n_re > 0) ? sqrtf(psum / (float)n_re) : 0.0f;
	if (rms < 1e-6f) { out->pbch_evm_pct = 100.0f; return; }
	float esum = 0.0f;
	for (int i = 0; i < n_re; i++) {
		const float dr = fabsf(ws->nr_pbch_zr[i] / rms) - ND_SQRT1_2;
		const float di = fabsf(ws->nr_pbch_zi[i] / rms) - ND_SQRT1_2;
		esum += dr * dr + di * di;
	}
	out->pbch_evm_pct = 100.0f * sqrtf(esum / (float)n_re);
	out->pbch_const_n = 0U;
	for (int i = 0; i < n_re && out->pbch_const_n < NOVSA_CONST_MAX; i += 2) {
		const float cr = fmaxf(-3.9f, fminf(3.9f, ws->nr_pbch_zr[i] / rms));
		const float ci = fmaxf(-3.9f, fminf(3.9f, ws->nr_pbch_zi[i] / rms));
		out->pbch_const[out->pbch_const_n].i_q12 = (int16_t)lrintf(cr * 4096.0f);
		out->pbch_const[out->pbch_const_n].q_q12 = (int16_t)lrintf(ci * 4096.0f);
		out->pbch_const_n++;
	}
}

static float nr_dmrs_cfo_res(const float r0[60], const float i0[60],
			     const float r2[60], const float i2[60])
{
	const float sym_step = (1600.0f / 3.0f) * (1.0f + 144.0f / 2048.0f);
	float cr = 0.0f, ci = 0.0f;
	for (int p = 0; p < 60; p++) {
		cr += r2[p] * r0[p] + i2[p] * i0[p];
		ci += i2[p] * r0[p] - r2[p] * i0[p];
	}
	return atan2f(ci, cr) * (8000000.0f / (ND_TWO_PI * 2.0f * sym_step));
}

static bool try_pbch_hyp(nodss_ws_t *ws, int hyp, nodss_nr_vsa_t *out)
{
	const int id = out->pci, v = id % 4;
	float *llr = ws->nr_dec_work + 6752;
	float *sc_llr = llr + NODSS_NR_POLAR_N;
	uint8_t *psum = (uint8_t *)(sc_llr + 2 * NODSS_NR_POLAR_N);
	uint8_t *is_info = psum + 2 * NODSS_NR_POLAR_N;
	memset(llr, 0, NODSS_NR_POLAR_N * sizeof(float));
	uint32_t dx1 = 0U, dx2 = 0U, sx1 = 0U, sx2 = 0U;
	novsa_gold_init((uint32_t)((((hyp + 1) * (id / 4 + 1)) << 11) + ((hyp + 1) << 6) + v), &dx1, &dx2);
	novsa_gold_init((uint32_t)id, &sx1, &sx2);
	nr_gold_adv(&sx1, &sx2, (hyp & 3) * NODSS_NR_PBCH_E);
	float h_sum = 0.0f, d_diff = 0.0f, d0r[60], d0i[60];
	memset(d0r, 0, sizeof(d0r));
	memset(d0i, 0, sizeof(d0i));
	int n_h = 0, n_diff = 0, n_re = 0, e = 0;
	for (int sym = 0; sym < 3; sym++) {
		const float *row = ws->nr_ssb_y + sym * 2 * NODSS_NR_SSB_TONES;
		uint8_t valid[60];
		memset(valid, 0, sizeof(valid));
		int prev_p = -1;
		for (int p = 0; p < 60; p++) {
			const int k = 4 * p + v;
			if (sym == 1 && k >= 48 && k < 192) { prev_p = -1; continue; }
			const float pr = (1.0f - 2.0f * (float)novsa_gold_bit(&dx1, &dx2)) * ND_SQRT1_2;
			const float pi = (1.0f - 2.0f * (float)novsa_gold_bit(&dx1, &dx2)) * ND_SQRT1_2;
			const float hr = row[2 * k] * pr + row[2 * k + 1] * pi;
			const float hi = row[2 * k + 1] * pr - row[2 * k] * pi;
			ws->nr_dmrs_hr[p] = hr; ws->nr_dmrs_hi[p] = hi;
			if (sym == 0) { d0r[p] = hr; d0i[p] = hi; }
			valid[p] = 1U;
			h_sum += hr * hr + hi * hi; n_h++;
			if (prev_p >= 0 && prev_p == p - 1) {
				const float dr = hr - ws->nr_dmrs_hr[prev_p], di = hi - ws->nr_dmrs_hi[prev_p];
				d_diff += dr * dr + di * di; n_diff++;
			}
			prev_p = p;
		}
		for (int k = 0; k < NODSS_NR_SSB_TONES; k++) {
			if ((k % 4) == v || (sym == 1 && k >= 48 && k < 192)) continue;
			float er = 0.0f, ei = 0.0f;
			dmrs_interp(ws->nr_dmrs_hr, ws->nr_dmrs_hi, valid, v, k, &er, &ei);
			const float nn = er * er + ei * ei + 1e-9f;
			const float zr = (row[2 * k] * er + row[2 * k + 1] * ei) / nn;
			const float zi = (row[2 * k + 1] * er - row[2 * k] * ei) / nn;
			if (n_re < 432) { ws->nr_pbch_zr[n_re] = zr; ws->nr_pbch_zi[n_re] = zi; n_re++; }
			const float s0 = novsa_gold_bit(&sx1, &sx2) ? -1.0f : 1.0f;
			const float s1 = novsa_gold_bit(&sx1, &sx2) ? -1.0f : 1.0f;
			const int n0 = e % NODSS_NR_POLAR_N; llr[g_pbch_sub[n0 / 16] * 16 + (n0 % 16)] += zr * s0; e++;
			const int n1 = e % NODSS_NR_POLAR_N; llr[g_pbch_sub[n1 / 16] * 16 + (n1 % 16)] += zi * s1; e++;
		}
	}
	uint8_t c[NODSS_NR_PBCH_K];
	pbch_polar_sc(llr, c, sc_llr, psum, is_info);
	if (!pbch_unpack_mib(c, hyp >> 2, out)) return false;
	out->dmrs_cfo_res_hz = nr_dmrs_cfo_res(d0r, d0i, ws->nr_dmrs_hr, ws->nr_dmrs_hi);
	compute_pbch_vsa(ws, n_re, (n_h > 0) ? (h_sum / (float)n_h) : 0.0f, d_diff, n_diff, out);
	return true;
}

static float nr_sss_cfo_corr(const nodss_ws_t *ws, const float *h, const float *sy,
			     int nid2, int pci, float sym_step)
{
	const int m0 = 15 * (pci / 336) + 5 * nid2;
	const int m1 = (pci / 3) % 112;
	float cr = 0.0f, ci = 0.0f;
	for (int k = 0; k < 127; k++) {
		const float pv = (float)ws->nr_pss_x0[(k + 43 * nid2) % 127];
		const float sv = (float)(ws->nr_sss_x0[(k + m0) % 127] * ws->nr_sss_x1[(k + m1) % 127]);
		const float ar = pv * h[2 * k], ai = pv * h[2 * k + 1];
		const float br = sv * sy[2 * k], bi = sv * sy[2 * k + 1];
		cr += br * ar + bi * ai;
		ci += bi * ar - br * ai;
	}
	return atan2f(ci, cr) * (8000000.0f / (ND_TWO_PI * 2.0f * sym_step));
}

static bool nr_identify_sss(nodss_ws_t *ws, const float *x, int nid2, float t0,
			    float sym_step, float *cfo_corr_hz, nodss_nr_vsa_t *out)
{
	float *h = ws->nr_dec_work + 6240;
	float *z = h + 2 * 127;
	float *sy = ws->nr_ssb_y;
	ssb_dft(x, t0, -64, 127, h);
	ssb_dft(x, t0 + 2.0f * sym_step, -64, 127, sy);
	float e = 0.0f;
	for (int k = 0; k < 127; k++) {
		float re = 0.0f, im = 0.0f;
		for (int j = (k < 8 ? 0 : k - 8); j <= k + 8 && j < 127; j++) {
			const float pv = (float)ws->nr_pss_x0[(j + 43 * nid2) % 127];
			re += pv * h[2 * j]; im += pv * h[2 * j + 1];
		}
		z[2 * k] = sy[2 * k] * re + sy[2 * k + 1] * im;
		z[2 * k + 1] = sy[2 * k + 1] * re - sy[2 * k] * im;
		e += z[2 * k] * z[2 * k] + z[2 * k + 1] * z[2 * k + 1];
	}
	float second = 0.0f;
	for (int id = nid2; id < 1008; id += 3) {
		const int m0 = 15 * (id / 336) + 5 * nid2, m1 = (id / 3) % 112;
		float re = 0.0f, im = 0.0f;
		for (int k = 0; k < 127; k++) {
			const float sv = (float)(ws->nr_sss_x0[(k + m0) % 127] * ws->nr_sss_x1[(k + m1) % 127]);
			re += sv * z[2 * k]; im += sv * z[2 * k + 1];
		}
		const float v = (re * re + im * im) / (127.0f * e + 1e-9f);
		if (v > out->sss_metric) {
			second = out->sss_metric; out->sss_metric = v; out->pci = id;
		} else if (v > second) { second = v; }
	}
	if (out->sss_metric < 0.08f || out->sss_metric < 1.3f * second) return false;
	*cfo_corr_hz = nr_sss_cfo_corr(ws, h, sy, nid2, out->pci, sym_step);
	out->nid1 = out->pci / 3;
	out->nid2 = nid2;
	out->ok = true;
	return true;
}

static double nr_half_frame_start_16m(double ssb_start_16m, int ssb_idx)
{
	/* Case A FR1 15 kHz symbol starts: beam {0,1,2,3} -> sym {2, 8, 16, 22}. */
	static const int ssb_sym_tab[4] = { 2, 8, 16, 22 };
	const int sym_abs = ssb_sym_tab[ssb_idx & 3];
	const int slot = sym_abs / 14;
	const int l = sym_abs % 14;
	double off_30m = (double)(slot * 30720);
	off_30m += (l < 7) ? (2208.0 + (double)(l - 1) * 2192.0) : (17568.0 + (double)(l - 8) * 2192.0);
	off_30m += 144.0; /* useful part start after 144-sample CP */
	return ssb_start_16m - off_30m * (NODSS_FS_16M / NODSS_FS_30M);
}

int nodss_nr_vsa_16m(const uint32_t *words, int n_words, float nr_off_hz,
		     uint32_t carrier_khz, nodss_ws_t *ws, nodss_nr_vsa_t *out)
{
	if (!words || !ws || !out || !ws->ready || n_words < 4000) return -1;
	memset(out, 0, sizeof(*out));
	int nid2 = 0, raw_pos = 0;
	float coarse_cfo = 0.0f, met = 0.0f;
	pss_search_16m(words, n_words, nr_off_hz, ws, &nid2, &raw_pos, &coarse_cfo, &met);
	if (met <= 0.05f) return -1;
	const int from = (raw_pos - 120 * ND_DEC_6 < 0) ? 0 : (raw_pos - 120 * ND_DEC_6);
	float *x_dec = ws->nr_dec_work;
	const int m = ssb_mix_decim(words, n_words, from, ND_DEC_6, coarse_cfo, x_dec, 420);
	if (m < 180) return -1;
	float bm = 0.0f, bpos = 0.0f, bcfo = 0.0f;
	float *rr = ws->nr_dec_work + 6240, *ri = rr + ND_PSS_LEN;
	for (int s = -8; s <= 8; s++) {
		float cm = 0.0f, cp = 0.0f;
		pss_corr_single(ws->nr_pss_x0, x_dec, m, nid2, (float)s * 500.0f, rr, ri, &cm, &cp);
		if (cm > bm) { bm = cm; bpos = cp; bcfo = (float)s * 500.0f; }
	}
	if (bm <= 0.05f) return -1;
	out->pss_metric = bm;
	out->cfo_hz = (coarse_cfo + bcfo) - nr_off_hz;
	out->ssb_start_16m = (double)from + (double)bpos * (double)ND_DEC_6 + (double)(ND_DEC_6 - 1);
	const int start = (int)llround(out->ssb_start_16m) - 24 * 2;
	if (start < 0 || ssb_mix_decim(words, n_words, start, 2, nr_off_hz + out->cfo_hz, x_dec, 2340) < 2325) {
		return -1;
	}
	const float sym_step = (1600.0f / 3.0f) * (1.0f + 144.0f / 2048.0f);
	const float t0 = 24.0f + (float)(out->ssb_start_16m - (double)(start + 24 * 2)) * 0.5f;
	float cfo_corr = 0.0f;
	if (!nr_identify_sss(ws, x_dec, nid2, t0, sym_step, &cfo_corr, out)) return -1;
	if (fabsf(cfo_corr) < 2500.0f) {
		out->cfo_hz += cfo_corr;
		(void)ssb_mix_decim(words, n_words, start, 2, nr_off_hz + out->cfo_hz, x_dec, 2340);
	}
	const double f_hz = (double)carrier_khz * 1000.0 + (double)nr_off_hz;
	out->cfo_ppm = (f_hz > 1.0) ? (float)((double)out->cfo_hz * 1.0e6 / f_hz) : 0.0f;
	for (int s = 0; s < 3; s++) {
		ssb_dft(x_dec, t0 + (float)(s + 1) * sym_step, -120, NODSS_NR_SSB_TONES,
			ws->nr_ssb_y + 2 * NODSS_NR_SSB_TONES * s);
	}
	for (int i = 0; i < 8 && !out->mib_ok; i++) {
		out->ssb_idx = i & 3;
		out->mib_ok = try_pbch_hyp(ws, i, out);
	}
	if (!out->mib_ok) return 1;
	nodss_ss0_rel16_map(out->ss0, out->ssb_idx, &out->ss0_ctrl_sym, &out->ss0_slot_a, &out->ss0_slot_b);
	out->frame_start_16m = nr_half_frame_start_16m(out->ssb_start_16m, out->ssb_idx);
	return 0;
}
