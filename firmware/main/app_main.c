/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS v1.0.0: Standalone bare ESP32-S3 receive-only Joint 4G LTE + 5G NR
 * Rel-16 DSS Coexistence & 5G NR Vector Signal Analyzer. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "esp_heap_caps.h"
#include "esp_sdr/esp_sdr.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "nodss.h"
#include "nvs_flash.h"
#include "sdr_os.h"
#include "watcher_trial.h"

#define APP_FRAME_CYC    2400000ULL
#define APP_LEAD_US      40U
#define APP_WAIT_US      6000U
#define APP_FULL_JSON_SZ 24576U

typedef struct {
	uint32_t carrier_khz;
	float    nr_off_hz;
} dss_target_t;

static const dss_target_t g_targets[4] = {
	{ 2120000U, 450000.0f }, /* Band 4 LTE + n66 NR PCI 156 SS0=11 */
	{ 1975000U, 450000.0f }, /* Band 2 LTE + n25 NR PCI 156 SS0=8  */
	{ 1937500U, 450000.0f }, /* Band 2 live control carrier        */
	{ 2174550U, 0.0f },      /* n66 NR PCI 821 VSA check           */
};

typedef struct {
	nodss_ws_t            *ws;
	nodss_frame_summary_t *sum;
	uint32_t              *words;
	int16_t               *iq40;
	char                  *full_json;
	size_t                 full_pos;
	int                    lte_mib_cnt;
	int                    nr_mib_cnt;
} app_ctx_t;

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
static void jcat(app_ctx_t *ctx, const char *s)
{
	if (!ctx || !ctx->full_json || !s || ctx->full_pos + 1U >= APP_FULL_JSON_SZ) return;
	const size_t rem = APP_FULL_JSON_SZ - ctx->full_pos;
	const int w = snprintf(ctx->full_json + ctx->full_pos, rem, "%s", s);
	if (w > 0) ctx->full_pos += ((size_t)w < rem) ? (size_t)w : (rem - 1U);
}
#endif

static void *psram_calloc(size_t n, size_t sz)
{
	void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
	if (!p) p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT);
	return p;
}

static int lock_gain(uint32_t f_khz, int lpf, enum esp_sdr_rate rate)
{
	static const int gains[7] = { 52, 48, 44, 40, 36, 32, 28 };
	(void)esp_sdr_rx_set_lpf(lpf);
	(void)esp_sdr_set_freq_khz(f_khz);
	for (int i = 0; i < 7; i++) {
		if (esp_sdr_rx_set_gain(gains[i]) != 0) continue;
		struct esp_sdr_rx_burst b = { 0 };
		if (esp_sdr_rx_capture_at(rate, 2048U, &b, 0U, 0U, NULL) != 0 ||
		    !b.words || b.count < 256U) continue;
		float si = 0.0f, sq = 0.0f, s2 = 0.0f;
		int max_abs = 0;
		for (size_t k = 0U; k < b.count; k++) {
			const int ii = (int)esp_sdr_rx_i(b.words[k]);
			const int qq = (int)esp_sdr_rx_q(b.words[k]);
			const int ai = (ii < 0) ? -ii : ii, aq = (qq < 0) ? -qq : qq;
			if (ai > max_abs) max_abs = ai;
			if (aq > max_abs) max_abs = aq;
			si += (float)ii; sq += (float)qq; s2 += (float)(ii * ii + qq * qq);
		}
		const float cnt = (float)b.count;
		const float var = (s2 / cnt) - ((si / cnt) * (si / cnt) + (sq / cnt) * (sq / cnt));
		const float rms = (var > 0.0f) ? sqrtf(var) : 0.0f;
		if (max_abs < 200 && rms <= 32.0f) return gains[i];
	}
	(void)esp_sdr_rx_set_gain(28);
	return 28;
}

static int capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
			uint32_t *words_out, uint64_t *t0_out)
{
	struct esp_sdr_rx_span sp = { 0 };
	if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
				       max_wait_us, NULL, NULL, &sp) != 0) {
		return -1;
	}
	if (sp.count < ESP_SDR_RX_SPAN_MAX) return -1;
	esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
	if (t0_out) *t0_out = sp.t0;
	return 0;
}

static uint64_t advance_cyc(uint64_t base, uint64_t period, uint64_t lead_cyc)
{
	const uint64_t now = sdr_cycles64() + lead_cyc;
	if (base >= now || period == 0ULL) return base;
	const uint64_t k = (now - base + period - 1ULL) / period;
	return base + k * period;
}

static void wait_until_near(uint64_t cap_at)
{
	for (int w = 0; w < 30; w++) {
		const int64_t rem = (int64_t)(cap_at - sdr_cycles64());
		if (rem <= 720000LL) return; /* <= 3.0 ms left */
		int64_t ms = (rem - 480000LL) / 240000LL;
		if (ms < 1LL) ms = 1LL;
		if (ms > 10LL) ms = 10LL;
		vTaskDelay(pdMS_TO_TICKS((uint32_t)ms));
	}
}

static bool lock_lte_and_ppb(app_ctx_t *ctx, uint32_t f_khz, novsa_cell_t *cell_out,
			     uint64_t *sf0_cyc_out, int32_t *ppb_out)
{
	(void)esp_sdr_set_freq_corr_ppb(0);
	const int gain = lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
	float max_pss = 0.0f;
	for (int t = 0; t < 16; t++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->words, &t0) != 0) continue;
		if (novsa_sync_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, &ctx->ws->lte_ws, cell_out) != 0) {
			if (cell_out->pss_metric > max_pss) max_pss = cell_out->pss_metric;
			vTaskDelay(pdMS_TO_TICKS(2));
			continue;
		}
		int64_t sf_off = llround(cell_out->sf_start_16m * 15.0);
		if (cell_out->sf_idx == 5) sf_off += 1200000LL;
		uint64_t sf0_cyc = (uint64_t)((int64_t)t0 + sf_off);
		const int32_t ppb = -(int32_t)lroundf(cell_out->cfo_hz * 1e6f / (float)f_khz);
		(void)esp_sdr_set_freq_corr_ppb(ppb);
		(void)esp_sdr_set_freq_khz(f_khz);
		vTaskDelay(pdMS_TO_TICKS(2));
		cell_out->cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
		sdr_console_printf("[NODSS] SYNC f=%lu g=%d pci=%d sf=%d pss=%.3f sss=%.3f ppb=%ld res=%.0f\n",
				   (unsigned long)f_khz, gain, cell_out->pci, cell_out->sf_idx,
				   cell_out->pss_metric, cell_out->sss_metric, (long)ppb, cell_out->cfo_hz);
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		for (int m = 0; m < 4 && !cell_out->mib_ok; m++) {
			const uint64_t target = advance_cyc(sf0_cyc, fcyc, 480000ULL);
			const uint64_t cap_at = target - 12000ULL;
			wait_until_near(cap_at);
			uint64_t mt0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_16MSPS, cap_at, APP_WAIT_US, ctx->words, &mt0) == 0) {
				const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
				if (novsa_decode_mib_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX,
							 &ctx->ws->lte_ws, cell_out, sf0_pos) == 0) {
					sf0_cyc = target;
					break;
				}
			}
		}
		if (cell_out->mib_ok) {
			sdr_console_printf("[NODSS] MIB_OK f=%lu pci=%d sfn=%d nprb=%d ports=%d\n",
					   (unsigned long)f_khz, cell_out->pci, cell_out->sfn,
					   cell_out->nprb, cell_out->ports);
			*sf0_cyc_out = sf0_cyc;
			*ppb_out = ppb;
			return true;
		}
		sdr_console_printf("[NODSS] MIB_FAIL f=%lu pci=%d\n", (unsigned long)f_khz, cell_out->pci);
		(void)esp_sdr_set_freq_corr_ppb(0);
		(void)esp_sdr_set_freq_khz(f_khz);
	}
	sdr_console_printf("[NODSS] NO_SYNC f=%lu g=%d max_pss=%.3f\n", (unsigned long)f_khz, gain, max_pss);
	return false;
}

static void probe_coexist_16m(app_ctx_t *ctx, const dss_target_t *tgt,
			      const novsa_cell_t *locked_lte, uint64_t *sf0_cyc, uint64_t fcyc)
{
	nodss_coexist_t cand;
	bool have_any = false;
	ctx->sum->coexist.lte = *locked_lte;
	for (int i = 0; i < 12; i++) {
		uint64_t target = advance_cyc(*sf0_cyc, fcyc, 480000ULL);
		const uint64_t k_frames = (target >= *sf0_cyc) ? ((target - *sf0_cyc + fcyc / 2ULL) / fcyc) : 0ULL;
		const int want_odd = (i >= 8 && i < 10) ? 1 : 0;
		if ((((uint64_t)locked_lte->sfn + k_frames) & 1ULL) != (uint64_t)want_odd) {
			target += fcyc;
		}
		const bool sf5 = (i >= 10);
		const uint64_t cap_at = (sf5 ? (target + fcyc / 2ULL) : target) - 12000ULL;
		wait_until_near(cap_at);
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, cap_at, APP_WAIT_US, ctx->words, &t0) == 0) {
			(void)nodss_coexist_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX,
						tgt->carrier_khz, tgt->nr_off_hz, ctx->ws, &cand);
			sdr_console_printf("[NODSS] COEX i=%d sf5=%d sfn=%d lte_mib=%d lcfo=%.1f nr=%d/%d ncfo=%.1f dmrs_res=%.1f lo_res=%ld pci=%d beam=%d pss=%.3f d_us=%.3f d_ppm=%.4f\n",
					   i, sf5 ? 1 : 0, cand.lte.sfn, cand.lte.mib_ok ? 1 : 0, (double)cand.lte.cfo_hz,
					   cand.nr.ok ? 1 : 0, cand.nr.mib_ok ? 1 : 0, (double)cand.nr.cfo_hz,
					   (double)cand.nr.dmrs_cfo_res_hz, (long)-esp_sdr_get_lo_residual_hz(),
					   cand.nr.pci, cand.nr.ssb_idx, cand.nr.pss_metric,
					   cand.delta_frame_us, cand.delta_cfo_ppm);
			if (cand.both_mib_ok) {
				ctx->sum->coexist = cand;
				if (!sf5) {
					*sf0_cyc = (uint64_t)((int64_t)t0 + llround(cand.lte.sf_start_16m * 15.0));
				}
				return;
			}
			if (!have_any || (cand.nr.mib_ok && !ctx->sum->coexist.nr.mib_ok) ||
			    (cand.nr.ok && !ctx->sum->coexist.nr.ok)) {
				ctx->sum->coexist = cand;
				if (!cand.lte.mib_ok) ctx->sum->coexist.lte = *locked_lte;
				have_any = true;
			}
		} else {
			sdr_console_printf("[NODSS] COEX i=%d cap_fail\n", i);
		}
	}
}

static void probe_nr_direct_16m(app_ctx_t *ctx, const dss_target_t *tgt, bool keep_ppb)
{
	const uint32_t nr_khz = (uint32_t)((int32_t)tgt->carrier_khz + (int32_t)lroundf(tgt->nr_off_hz / 1000.0f));
	if (!keep_ppb) (void)esp_sdr_set_freq_corr_ppb(0);
	const int gain = lock_gain(nr_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
	nodss_nr_vsa_t best;
	memset(&best, 0, sizeof(best));
	for (int i = 0; i < 16; i++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->words, &t0) == 0) {
			nodss_nr_vsa_t nr;
			(void)nodss_nr_vsa_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, 0.0f, nr_khz, ctx->ws, &nr);
			if (nr.mib_ok || (nr.ok && !best.mib_ok && nr.sss_metric > best.sss_metric) ||
			    (!best.ok && nr.pss_metric > best.pss_metric)) {
				best = nr;
			}
			if (nr.mib_ok) break;
		}
		vTaskDelay(pdMS_TO_TICKS(2));
	}
	sdr_console_printf("[NODSS] NR_DIRECT f=%lu g=%d ok=%d mib=%d pci=%d beam=%d sfn=%d ss0=%d evm=%.2f sinr=%.2f cfo=%.1f dmrs_res=%.1f lo_res=%ld\n",
			   (unsigned long)nr_khz, gain, best.ok ? 1 : 0, best.mib_ok ? 1 : 0,
			   best.pci, best.ssb_idx, best.sfn, best.ss0, best.pbch_evm_pct, best.ss_sinr_db,
			   (double)best.cfo_hz, (double)best.dmrs_cfo_res_hz, (long)-esp_sdr_get_lo_residual_hz());
	if (best.mib_ok || (best.ok && !ctx->sum->coexist.nr.ok)) {
		ctx->sum->coexist.nr = best;
		ctx->sum->coexist.both_mib_ok = false; /* keep joint flag strict */
	}
}

static void sweep_mbsfn_40m(app_ctx_t *ctx, const dss_target_t *tgt,
			    const novsa_cell_t *locked_lte, uint64_t sf0_cyc, uint64_t fcyc)
{
	(void)lock_gain(tgt->carrier_khz, 12, ESP_SDR_RATE_40MSPS);
	const uint64_t lead_cyc = (uint64_t)APP_LEAD_US * 240ULL;
	int ok_cnt = 0;
	for (int pass = 0; pass < 2; pass++) {
		for (int sf = 0; sf < 10; sf++) {
			const uint64_t base = sf0_cyc + ((uint64_t)sf * fcyc) / 10ULL;
			const uint64_t target = advance_cyc(base, fcyc, 720000ULL);
			const uint64_t cap_at = target - lead_cyc;
			wait_until_near(cap_at);
			uint64_t t0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_40MSPS, cap_at, APP_WAIT_US,
					 ctx->words, &t0) != 0) continue;
			const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
			novsa_unpack_words(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->iq40);
			nodss_sf_dss_t res;
			if (nodss_analyze_sf_40m(ctx->ws, ctx->iq40, (int)ESP_SDR_RX_SPAN_MAX,
						 locked_lte, sf, lead_40m,
						 tgt->nr_off_hz, &res) != 0) continue;
			if (res.ok && res.cfi_ok && res.fdd_ctrl_sf) {
				const int64_t dcyc = llround((res.sym0_pos_40m - lead_40m) * 6.0);
				if (dcyc > -24000LL && dcyc < 24000LL) {
					sf0_cyc = (uint64_t)((int64_t)sf0_cyc + dcyc);
				}
			}
			ok_cnt++;
			if (!ctx->sum->sf[sf].ok ||
			    res.crs_sinr_sym0_db > ctx->sum->sf[sf].crs_sinr_sym0_db) {
				ctx->sum->sf[sf] = res;
			}
		}
	}
	sdr_console_printf("[NODSS] MBSFN_SWEEP f=%lu ok_caps=%d/20\n",
			   (unsigned long)tgt->carrier_khz, ok_cnt);
}

static bool alloc_ctx(app_ctx_t *ctx)
{
	memset(ctx, 0, sizeof(*ctx));
	ctx->ws = (nodss_ws_t *)psram_calloc(1U, sizeof(*ctx->ws));
	ctx->sum = (nodss_frame_summary_t *)psram_calloc(1U, sizeof(*ctx->sum));
	ctx->words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
	ctx->iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	ctx->full_json = (char *)psram_calloc(APP_FULL_JSON_SZ, sizeof(char));
	if (!ctx->full_json) return false;
#endif
	return ctx->ws && ctx->sum && ctx->words && ctx->iq40;
}

static void free_ctx(app_ctx_t *ctx)
{
	if (!ctx) return;
	free(ctx->ws);
	free(ctx->sum);
	free(ctx->words);
	free(ctx->iq40);
	free(ctx->full_json);
	memset(ctx, 0, sizeof(*ctx));
}

static bool run_dss_target(app_ctx_t *ctx, const dss_target_t *tgt, int out_cnt)
{
	memset(ctx->sum, 0, sizeof(*ctx->sum));
	ctx->sum->coexist.carrier_khz = tgt->carrier_khz;
	ctx->sum->coexist.nr_off_hz = tgt->nr_off_hz;
	uint64_t sf0_cyc = 0ULL;
	int32_t ppb = 0;
	novsa_cell_t locked_lte;
	memset(&locked_lte, 0, sizeof(locked_lte));
	bool lte_locked = false;
	if (tgt->nr_off_hz != 0.0f) {
		lte_locked = lock_lte_and_ppb(ctx, tgt->carrier_khz, &locked_lte, &sf0_cyc, &ppb);
		if (lte_locked) {
			const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
			probe_coexist_16m(ctx, tgt, &locked_lte, &sf0_cyc, fcyc);
			sweep_mbsfn_40m(ctx, tgt, &locked_lte, sf0_cyc, fcyc);
		}
	}
	if (!ctx->sum->coexist.nr.mib_ok && tgt->carrier_khz != 1937500U) {
		probe_nr_direct_16m(ctx, tgt, lte_locked);
	}
	nodss_summarize_frame(ctx->sum);
	if (ctx->sum->coexist.lte.mib_ok) ctx->lte_mib_cnt++;
	if (ctx->sum->coexist.nr.mib_ok) ctx->nr_mib_cnt++;
	char json[3072];
	if (nodss_format_json(ctx->sum, json, (int)sizeof(json)) >= 0) {
		sdr_console_printf("NODSS_JSON=%s\n", json);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		if (out_cnt > 0) jcat(ctx, ",");
		jcat(ctx, json);
#else
		(void)out_cnt;
#endif
		return true;
	}
	(void)out_cnt;
	sdr_console_printf("[NODSS] JSON_ERROR\n");
	return false;
}

#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
#include <errno.h>
#include <esp_sdr/esp_sdr_tx.h>
#include "softsim_gate.h"
#include "nodss_ul_probe.h"

static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain) __attribute__((used));
static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain)
{
    const int rc = softsim_gate_require_tx(gate);
    if (rc != 0) return rc;
    return esp_sdr_tx_set_gain(gain);
}

static void sdr_tx_banner(void)
{
    softsim_gate_t gate = {0};
    const int rc = sdr_tx_set_gain_gated(&gate, 0);
    printf("[SDR-TX] SoftSIM-gated RX/TX variant enabled (unarmed rc=%d; load 130-hex TLV to arm)\n", rc);
}
#endif

void app_main(void)
{
#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
    sdr_tx_banner();
#endif

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	wt_ctx_t trial;
	if (!watcher_trial_preflight(&trial)) return;
#else
	esp_err_t err = nvs_flash_init();
	if (err == ESP_ERR_NVS_NO_FREE_PAGES || err == ESP_ERR_NVS_NEW_VERSION_FOUND) {
		(void)nvs_flash_erase();
		(void)nvs_flash_init();
	}
#endif
	sdr_os_init();
	if (esp_sdr_init() != 0) {
		sdr_console_printf("[NODSS] esp_sdr_init failed\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "nodss_fw", "nodss", NULL,
				     "{\"app\":\"nodss_fw\",\"v\":\"" NODSS_VERSION "\",\"ok\":false,\"reason\":\"sdr_init\"}");
#endif
		return;
	}
	app_ctx_t ctx;
	if (!alloc_ctx(&ctx)) {
		sdr_console_printf("[NODSS] OOM\n");
		free_ctx(&ctx);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		watcher_trial_finish(&trial, "nodss_fw", "nodss", NULL,
				     "{\"app\":\"nodss_fw\",\"v\":\"" NODSS_VERSION "\",\"ok\":false,\"reason\":\"oom\"}");
#endif
		return;
	}
	nodss_ws_init(ctx.ws);
	(void)esp_sdr_set_freq_khz(2120000U);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	vTaskDelay(pdMS_TO_TICKS(1000));
	jcat(&ctx, "{\"v\":\"" NODSS_VERSION "\",\"app\":\"nodss_fw\",\"targets\":[");
#else
	vTaskDelay(pdMS_TO_TICKS(3000));
#endif
	sdr_console_printf("[NODSS] v" NODSS_VERSION " receive-only DSS analyzer ready\n");
	int targets_ok = 0;
	for (int i = 0; i < 4; i++) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
		if (watcher_trial_deadline_reached(&trial)) break;
#endif
		if (run_dss_target(&ctx, &g_targets[i], targets_ok)) targets_ok++;
	}
	sdr_console_printf("[NODSS] DONE\n");
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
	jcat(&ctx, "]}\n");
	char sum[256];
	(void)snprintf(sum, sizeof(sum),
		       "{\"app\":\"nodss_fw\",\"v\":\"" NODSS_VERSION "\",\"seq\":%lu,\"ok\":true,\"targets_ok\":%d,\"lte_mib\":%d,\"nr_mib\":%d,\"reason\":\"done\"}",
		       (unsigned long)trial.seq, targets_ok, ctx.lte_mib_cnt, ctx.nr_mib_cnt);
	watcher_trial_finish(&trial, "nodss_fw", "nodss", ctx.full_json, sum);
#endif
	free_ctx(&ctx);
}
