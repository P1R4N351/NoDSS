/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS: Joint 16 MS/s LTE+NR coexistence analyzer, 40 MS/s Rel-16
 * MBSFN CRS-blanking detector, NR PRB overlap power monitor & JSON formatter.
 * Zero heap, 0 B static .bss, strictly receive-only, zero PII. */
#include "nodss.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#define ND_SQRT1_2 0.70710678118654752440f

static double wrap_half_frame(double d)
{
	double r = fmod(d, NODSS_HALF_FRAME_16M);
	if (r > 0.5 * NODSS_HALF_FRAME_16M) r -= NODSS_HALF_FRAME_16M;
	if (r < -0.5 * NODSS_HALF_FRAME_16M) r += NODSS_HALF_FRAME_16M;
	return r;
}

int nodss_coexist_16m(const uint32_t *words, int n_words, uint32_t carrier_khz,
		      float nr_off_hz, nodss_ws_t *ws, nodss_coexist_t *out)
{
	if (!out) return -1;
	memset(out, 0, sizeof(*out));
	if (!words || !ws || !ws->ready || n_words < 16000 ||
	    carrier_khz == 0 || !isfinite(nr_off_hz)) return -1;
	out->carrier_khz = carrier_khz;
	out->nr_off_hz = nr_off_hz;
	if (novsa_sync_16m(words, n_words, &ws->lte_ws, &out->lte) == 0 && !out->lte.mib_ok) {
		(void)novsa_decode_mib_16m(words, n_words, &ws->lte_ws, &out->lte, out->lte.sf_start_16m);
	}
	const float lte_cfo = out->lte.ok ? out->lte.cfo_hz : 0.0f;
	(void)nodss_nr_vsa_16m(words, n_words, nr_off_hz + lte_cfo, carrier_khz, ws, &out->nr);
	if (out->lte.ok && out->nr.ok) {
		out->nr.cfo_hz += lte_cfo;
		const double fnr = (double)carrier_khz * 1000.0 + (double)nr_off_hz;
		out->nr.cfo_ppm = (fnr > 1.0) ? (float)((double)out->nr.cfo_hz * 1.0e6 / fnr) : 0.0f;
	}
	out->both_mib_ok = (out->lte.mib_ok && out->nr.mib_ok);
	if (!out->lte.ok || !out->nr.ok) return -1;
	if (!out->both_mib_ok) return 1;
	out->delta_cfo_hz = out->nr.cfo_hz - out->lte.cfo_hz;
	const double f_hz = (double)carrier_khz * 1000.0;
	out->delta_cfo_ppm = (f_hz > 1.0) ? (float)((double)out->delta_cfo_hz * 1.0e6 / f_hz) : 0.0f;
	out->shared_clock = (fabsf(out->delta_cfo_ppm) <= NODSS_CLOCK_PPM_MAX);
	const int lte_half = (out->lte.sf_idx >= 5) ? 1 : 0;
	out->half_frame_match = (lte_half == out->nr.half_frame);
	int sd = (out->nr.sfn - out->lte.sfn) % 1024;
	if (sd > 511) sd -= 1024;
	if (sd < -512) sd += 1024;
	out->sfn_delta = sd;
	const double df = wrap_half_frame(out->nr.frame_start_16m - out->lte.sf_start_16m);
	out->delta_frame_us = (float)(df / 16.0);
	out->frame_aligned = (fabsf(out->delta_frame_us) <= NODSS_ALIGN_US_MAX);
	out->mbsfn_expected = (out->nr.ss0_ctrl_sym == 2U);
	out->timing_freq_compatible = out->shared_clock && out->frame_aligned;
	out->dss_compatible = out->timing_freq_compatible &&
	                      out->half_frame_match && out->sfn_delta == 0;
	return 0;
}

static void crs_port0_stats(const novsa_ws_t *ws, const novsa_cell_t *cell,
			    int sf, int l, float *pwr_out, float *sinr_db_out)
{
	const int ns = 2 * sf + (l / 7), ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * cell->pci + 1) + (uint32_t)(2 * cell->pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	const int skip = 2 * (110 - cell->nprb);
	for (int i = 0; i < skip; i++) (void)novsa_gold_bit(&x1, &x2);
	const int shift = ((ls == 0 ? 0 : 3) + (cell->pci % 6)) % 6;
	const int n_crs = 2 * cell->nprb;
	float h_pow = 0.0f, d_pow = 0.0f, prev_r = 0.0f, prev_i = 0.0f;
	for (int m = 0; m < n_crs; m++) {
		const float rr = novsa_gold_bit(&x1, &x2) ? -ND_SQRT1_2 : ND_SQRT1_2;
		const float ri = novsa_gold_bit(&x1, &x2) ? -ND_SQRT1_2 : ND_SQRT1_2;
		float yr = 0.0f, yi = 0.0f;
		novsa_grid_get(ws, l, 6 * m + shift, &yr, &yi);
		const float hr = yr * rr + yi * ri, hi = yi * rr - yr * ri;
		h_pow += hr * hr + hi * hi;
		if (m > 0) {
			const float dr = hr - prev_r, di = hi - prev_i;
			d_pow += dr * dr + di * di;
		}
		prev_r = hr; prev_i = hi;
	}
	const float mean_p = h_pow / (float)n_crs;
	const float sig_n = (n_crs > 1) ? (0.5f * d_pow / (float)(n_crs - 1)) : 1e-9f;
	const float sig_p = fmaxf(mean_p - sig_n, mean_p * 1e-4f);
	const float snr_lin = fmaxf((mean_p - sig_n) / fmaxf(sig_n, 1e-12f), 1e-4f);
	*pwr_out = sig_p;
	*sinr_db_out = 10.0f * log10f(snr_lin);
}

static void measure_prb_overlap(const novsa_ws_t *ws, int nprb, float nr_off_hz,
				nodss_sf_dss_t *out)
{
	const int n_sc = 12 * nprb;
	const int c_sc = (n_sc / 2) + (int)lrintf(nr_off_hz / 15000.0f);
	const int lo = (c_sc - 120 < 0) ? 0 : (c_sc - 120);
	const int hi = (c_sc + 120 > n_sc) ? n_sc : (c_sc + 120);
	float excess_sum = 0.0f;
	for (int l = 0; l < NOVSA_SYMS; l++) {
		float p_in = 0.0f, p_out = 0.0f;
		int n_in = 0, n_out = 0;
		for (int k = 0; k < n_sc; k++) {
			float yr = 0.0f, yi = 0.0f;
			novsa_grid_get(ws, l, k, &yr, &yi);
			const float pw = yr * yr + yi * yi;
			if (k >= lo && k < hi) { p_in += pw; n_in++; }
			else { p_out += pw; n_out++; }
		}
		out->sym_nr_db[l] = 10.0f * log10f(((n_in > 0) ? (p_in / (float)n_in) : 0.0f) + 1e-12f);
		out->sym_outer_db[l] = 10.0f * log10f(((n_out > 0) ? (p_out / (float)n_out) : 0.0f) + 1e-12f);
		if (l >= 2) excess_sum += out->sym_nr_db[l] - out->sym_outer_db[l];
	}
	out->nr_excess_data_db = excess_sum / 12.0f;
}

int nodss_analyze_sf_40m(nodss_ws_t *ws, const int16_t *iq40, int n_samp,
			 const novsa_cell_t *lte, int sf, double lead_40m,
			 float nr_off_hz, nodss_sf_dss_t *out)
{
	if (!ws || !iq40 || !lte || !out || !ws->ready || sf < 0 || sf > 9) return -1;
	memset(out, 0, sizeof(*out));
	out->sf = sf;
	out->fdd_ctrl_sf = (sf == 0 || sf == 4 || sf == 5 || sf == 9);
	novsa_sf_res_t sf_res;
	memset(&sf_res, 0, sizeof(sf_res));
	if (novsa_extract_grid_and_crs(&ws->lte_ws, iq40, n_samp, lte, sf, lead_40m, &sf_res) != 0) {
		return -1;
	}
	out->sym0_pos_40m = sf_res.sym0_pos_40m;
	novsa_analyze_ctrl(&ws->lte_ws, lte, sf, &sf_res);
	out->cfi = (int)sf_res.ctrl.cfi;
	out->cfi_ok = sf_res.ctrl.ok;
	float p0 = 0.0f, s0 = 0.0f, p4 = 0.0f, s4 = 0.0f, p7 = 0.0f, s7 = 0.0f, p11 = 0.0f, s11 = 0.0f;
	crs_port0_stats(&ws->lte_ws, lte, sf, 0, &p0, &s0);
	crs_port0_stats(&ws->lte_ws, lte, sf, 4, &p4, &s4);
	crs_port0_stats(&ws->lte_ws, lte, sf, 7, &p7, &s7);
	crs_port0_stats(&ws->lte_ws, lte, sf, 11, &p11, &s11);
	out->crs_pwr_sym0 = p0;
	out->crs_sinr_sym0_db = s0;
	out->crs_pwr_data = (p4 + p7 + p11) / 3.0f;
	out->crs_sinr_data_db = (s4 + s7 + s11) / 3.0f;
	out->crs_coh_ratio = out->crs_pwr_data / fmaxf(out->crs_pwr_sym0, 1e-12f);
	out->mbsfn_drop_db = 10.0f * log10f(fmaxf(out->crs_pwr_sym0, 1e-12f) / fmaxf(out->crs_pwr_data, 1e-12f));
	out->is_mbsfn = (!out->fdd_ctrl_sf && out->mbsfn_drop_db >= NODSS_MBSFN_DROP_MIN &&
			 out->crs_sinr_data_db < (out->crs_sinr_sym0_db - 4.0f));
	measure_prb_overlap(&ws->lte_ws, lte->nprb, nr_off_hz, out);
	out->ok = true;
	return 0;
}

void nodss_summarize_frame(nodss_frame_summary_t *sum)
{
	if (!sum) return;
	sum->sf_valid_mask = 0U;
	sum->mbsfn_mask = 0U;
	sum->mbsfn_count = 0;
	sum->fdd_ctrl_max_drop_db = -99.0f;
	sum->mbsfn_min_drop_db = 99.0f;
	for (int s = 0; s < 10; s++) {
		const nodss_sf_dss_t *d = &sum->sf[s];
		if (!d->ok) continue;
		sum->sf_valid_mask |= (uint16_t)(1U << s);
		if (d->fdd_ctrl_sf && d->mbsfn_drop_db > sum->fdd_ctrl_max_drop_db) {
			sum->fdd_ctrl_max_drop_db = d->mbsfn_drop_db;
		}
		if (d->is_mbsfn) {
			sum->mbsfn_mask |= (uint16_t)(1U << s);
			sum->mbsfn_count++;
			if (d->mbsfn_drop_db < sum->mbsfn_min_drop_db) {
				sum->mbsfn_min_drop_db = d->mbsfn_drop_db;
			}
		}
	}
	if (sum->fdd_ctrl_max_drop_db < -90.0f) sum->fdd_ctrl_max_drop_db = 0.0f;
	if (sum->mbsfn_min_drop_db > 90.0f) sum->mbsfn_min_drop_db = 0.0f;
}

static bool append_json(char *buf, int limit, int *used, const char *format, ...)
{
	if (*used < 0 || *used >= limit) return false;
	va_list args;
	va_start(args, format);
	const int written = vsnprintf(buf + *used, (size_t)(limit - *used), format, args);
	va_end(args);
	if (written < 0 || written >= limit - *used) return false;
	*used += written;
	return true;
}

static const char *json_number(double value, bool valid, char text[32])
{
	if (!valid || !isfinite(value)) return "null";
	(void)snprintf(text, 32, "%.9g", value);
	return text;
}

static const char *json_bool(bool value, bool valid)
{
	return valid ? (value ? "true" : "false") : "null";
}

static bool fmt_lte(const novsa_cell_t *l, char *buf, int limit, int *used)
{
	char n[6][32];
	return append_json(buf, limit, used,
		"\"lte\":{\"ok\":%s,\"mib\":%s,\"pci\":%s,\"sfn\":%s,\"sf\":%s,"
		"\"nprb\":%s,\"ports\":%s,\"cfo_hz\":%s},",
		json_bool(l->ok, true), json_bool(l->mib_ok, true),
		json_number(l->pci, l->ok, n[0]), json_number(l->sfn, l->mib_ok, n[1]),
		json_number(l->sf_idx, l->ok, n[2]), json_number(l->nprb, l->mib_ok, n[3]),
		json_number(l->ports, l->mib_ok, n[4]), json_number(l->cfo_hz, l->ok, n[5]));
}

static bool fmt_nr(const nodss_nr_vsa_t *r, char *buf, int limit, int *used)
{
	char n[16][32];
	return append_json(buf, limit, used,
		"\"nr\":{\"ok\":%s,\"mib\":%s,\"pci\":%s,\"beam\":%s,\"sfn\":%s,\"half\":%s,"
		"\"k_ssb\":%s,\"c0\":%s,\"ss0\":%s,\"ss0_sym\":%s,\"slot_a\":%s,\"slot_b\":%s,"
		"\"cfo_hz\":%s,\"cfo_ppm\":%s,\"dmrs_cfo_res_hz\":%s,"
		"\"rsrp_db\":%s,\"sinr_db\":%s,\"pbch_evm_pct\":%s},",
		json_bool(r->ok, true), json_bool(r->mib_ok, true),
		json_number(r->pci, r->ok, n[0]), json_number(r->ssb_idx, r->mib_ok, n[1]),
		json_number(r->sfn, r->mib_ok, n[2]), json_number(r->half_frame, r->mib_ok, n[3]),
		json_number(r->k_ssb, r->mib_ok, n[4]), json_number(r->coreset0, r->mib_ok, n[5]),
		json_number(r->ss0, r->mib_ok, n[6]), json_number(r->ss0_ctrl_sym, r->mib_ok, n[7]),
		json_number(r->ss0_slot_a, r->mib_ok, n[8]), json_number(r->ss0_slot_b, r->mib_ok, n[9]),
		json_number(r->cfo_hz, r->ok, n[10]), json_number(r->cfo_ppm, r->ok, n[11]),
		json_number(r->dmrs_cfo_res_hz, r->mib_ok, n[12]),
		json_number(r->ss_rsrp_db, r->mib_ok, n[13]), json_number(r->ss_sinr_db, r->mib_ok, n[14]),
		json_number(r->pbch_evm_pct, r->mib_ok, n[15]));
}

static bool fmt_coexist(const nodss_coexist_t *c, char *buf, int limit, int *used)
{
	const bool verified = c->both_mib_ok;
	char n[4][32];
	return append_json(buf, limit, used,
		"\"coex\":{\"both_mib\":%s,\"half_match\":%s,\"sfn_delta\":%s,\"d_cfo_hz\":%s,"
		"\"d_cfo_ppm\":%s,\"d_frame_us\":%s,\"shared_clk\":%s,\"aligned\":%s,"
		"\"timing_freq_compatible\":%s,\"dss\":%s},",
		json_bool(verified, true), json_bool(c->half_frame_match, verified),
		json_number(c->sfn_delta, verified, n[0]), json_number(c->delta_cfo_hz, verified, n[1]),
		json_number(c->delta_cfo_ppm, verified, n[2]), json_number(c->delta_frame_us, verified, n[3]),
		json_bool(c->shared_clock, verified && isfinite(c->delta_cfo_ppm)),
		json_bool(c->frame_aligned, verified && isfinite(c->delta_frame_us)),
		json_bool(c->timing_freq_compatible, verified), json_bool(c->dss_compatible, true));
}

static bool fmt_mbsfn(const nodss_frame_summary_t *sum, char *buf, int limit, int *used)
{
	char n[5][32];
	bool ctrl_present = false;
	for (int s = 0; s < 10; s++) {
		if (sum->sf[s].ok && sum->sf[s].fdd_ctrl_sf) ctrl_present = true;
	}
	if (!append_json(buf, limit, used,
	    "\"mbsfn\":{\"valid_mask\":%u,\"mask\":%u,\"count\":%d,"
	    "\"ctrl_max_drop_db\":%s,\"min_drop_db\":%s,\"sfs\":[",
	    (unsigned)sum->sf_valid_mask, (unsigned)sum->mbsfn_mask, sum->mbsfn_count,
	    json_number(sum->fdd_ctrl_max_drop_db, ctrl_present, n[0]),
	    json_number(sum->mbsfn_min_drop_db, sum->mbsfn_count > 0, n[1]))) return false;
	for (int s = 0; s < 10; s++) {
		const nodss_sf_dss_t *d = &sum->sf[s];
		if (!append_json(buf, limit, used,
		    "%s{\"sf\":%d,\"ok\":%s,\"cfi\":%s,\"mbsfn\":%s,\"ctrl\":%s,"
		    "\"drop_db\":%s,\"s0_db\":%s,\"sd_db\":%s,\"nr_ex_db\":%s}",
		    s ? "," : "", s, json_bool(d->ok, true), json_number(d->cfi, d->ok && d->cfi_ok, n[0]),
		    json_bool(d->is_mbsfn, d->ok), json_bool(d->fdd_ctrl_sf, d->ok),
		    json_number(d->mbsfn_drop_db, d->ok, n[1]),
		    json_number(d->crs_sinr_sym0_db, d->ok, n[2]),
		    json_number(d->crs_sinr_data_db, d->ok, n[3]),
		    json_number(d->nr_excess_data_db, d->ok, n[4]))) return false;
	}
	return append_json(buf, limit, used, "]}}");
}

int nodss_format_json(const nodss_frame_summary_t *sum, char *buf, int max_len)
{
	if (!sum || !buf || max_len < 1) return -1;
	const nodss_coexist_t *c = &sum->coexist;
	int used = 0;
	char n[32];
	if (!append_json(buf, max_len, &used,
	    "{\"v\":\"%s\",\"rx_only\":true,\"carrier_khz\":%lu,\"nr_off_hz\":%s,",
	    NODSS_VERSION, (unsigned long)c->carrier_khz, json_number(c->nr_off_hz, true, n)) ||
	    !fmt_lte(&c->lte, buf, max_len, &used) ||
	    !fmt_nr(&c->nr, buf, max_len, &used) ||
	    !fmt_coexist(c, buf, max_len, &used) ||
	    !fmt_mbsfn(sum, buf, max_len, &used)) return -1;
	return used;
}
