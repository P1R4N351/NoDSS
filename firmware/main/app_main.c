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

#define APP_FRAME_CYC 2400000ULL
#define APP_LEAD_US   40U

typedef struct {
	uint32_t carrier_khz;
	float    nr_off_hz;
} dss_target_t;

static const dss_target_t g_targets[3] = {
	{ 2120000U, 450000.0f }, /* Band 4 LTE + n66 NR PCI 156 SS0=11 */
	{ 1975000U, 450000.0f }, /* Band 2 LTE + n25 NR PCI 156 SS0=8  */
	{ 1937500U, 450000.0f }, /* Band 2 live control carrier        */
};

typedef struct {
	nodss_ws_t            *ws;
	nodss_frame_summary_t *sum;
	uint32_t              *words;
	int16_t               *iq40;
} app_ctx_t;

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

static bool lock_lte_and_ppb(app_ctx_t *ctx, uint32_t f_khz, novsa_cell_t *cell_out,
			     uint64_t *sf0_cyc_out, int32_t *ppb_out)
{
	(void)esp_sdr_set_freq_corr_ppb(0);
	(void)lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
	for (int t = 0; t < 4; t++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->words, &t0) != 0) continue;
		if (novsa_sync_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, &ctx->ws->lte_ws, cell_out) != 0) {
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
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		for (int m = 0; m < 4 && !cell_out->mib_ok; m++) {
			const uint64_t target = advance_cyc(sf0_cyc, fcyc, 480000ULL);
			uint64_t mt0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_16MSPS, target - 12000ULL, 4000U, ctx->words, &mt0) == 0) {
				const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
				if (novsa_decode_mib_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX,
							 &ctx->ws->lte_ws, cell_out, sf0_pos) == 0) {
					sf0_cyc = target;
					break;
				}
			}
		}
		if (cell_out->mib_ok) {
			*sf0_cyc_out = sf0_cyc;
			*ppb_out = ppb;
			return true;
		}
		(void)esp_sdr_set_freq_corr_ppb(0);
		(void)esp_sdr_set_freq_khz(f_khz);
	}
	return false;
}

static void probe_coexist_16m(app_ctx_t *ctx, const dss_target_t *tgt,
			      const novsa_cell_t *locked_lte, uint64_t *sf0_cyc, uint64_t fcyc)
{
	nodss_coexist_t cand;
	bool have_any = false;
	ctx->sum->coexist.lte = *locked_lte;
	uint64_t target = advance_cyc(*sf0_cyc, fcyc, 480000ULL);
	for (int i = 0; i < 8; i++) {
		const bool sf5 = (i >= 6);
		const uint64_t cap_at = (sf5 ? (target + fcyc / 2ULL) : target) - 12000ULL;
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, cap_at, 4000U, ctx->words, &t0) == 0) {
			(void)nodss_coexist_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX,
						tgt->carrier_khz, tgt->nr_off_hz, ctx->ws, &cand);
			if (cand.both_mib_ok) {
				ctx->sum->coexist = cand;
				*sf0_cyc = target;
				return;
			}
			if (!have_any || (cand.nr.mib_ok && !ctx->sum->coexist.nr.mib_ok) ||
			    (cand.nr.ok && !ctx->sum->coexist.nr.ok)) {
				ctx->sum->coexist = cand;
				if (!cand.lte.mib_ok) ctx->sum->coexist.lte = *locked_lte;
				have_any = true;
			}
		}
		target += fcyc;
	}
}

static void sweep_mbsfn_40m(app_ctx_t *ctx, const dss_target_t *tgt,
			    const novsa_cell_t *locked_lte, uint64_t sf0_cyc, uint64_t fcyc)
{
	(void)lock_gain(tgt->carrier_khz, 12, ESP_SDR_RATE_40MSPS);
	const uint64_t lead_cyc = (uint64_t)APP_LEAD_US * 240ULL;
	for (int pass = 0; pass < 2; pass++) {
		for (int sf = 0; sf < 10; sf++) {
			const uint64_t base = sf0_cyc + ((uint64_t)sf * fcyc) / 10ULL;
			const uint64_t target = advance_cyc(base, fcyc, 720000ULL);
			uint64_t t0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_40MSPS, target - lead_cyc, 4000U,
					 ctx->words, &t0) != 0) continue;
			const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
			novsa_unpack_words(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->iq40);
			nodss_sf_dss_t res;
			if (nodss_analyze_sf_40m(ctx->ws, ctx->iq40, (int)ESP_SDR_RX_SPAN_MAX,
						 locked_lte, sf, lead_40m,
						 tgt->nr_off_hz, &res) != 0) continue;
			if (!ctx->sum->sf[sf].ok ||
			    res.crs_sinr_sym0_db > ctx->sum->sf[sf].crs_sinr_sym0_db) {
				ctx->sum->sf[sf] = res;
			}
		}
	}
}

static void run_dss_target(app_ctx_t *ctx, const dss_target_t *tgt)
{
	memset(ctx->sum, 0, sizeof(*ctx->sum));
	ctx->sum->coexist.carrier_khz = tgt->carrier_khz;
	ctx->sum->coexist.nr_off_hz = tgt->nr_off_hz;
	uint64_t sf0_cyc = 0ULL;
	int32_t ppb = 0;
	novsa_cell_t locked_lte;
	memset(&locked_lte, 0, sizeof(locked_lte));
	if (lock_lte_and_ppb(ctx, tgt->carrier_khz, &locked_lte, &sf0_cyc, &ppb)) {
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		probe_coexist_16m(ctx, tgt, &locked_lte, &sf0_cyc, fcyc);
		sweep_mbsfn_40m(ctx, tgt, &locked_lte, sf0_cyc, fcyc);
	}
	nodss_summarize_frame(ctx->sum);
	char json[3072];
	(void)nodss_format_json(ctx->sum, json, (int)sizeof(json));
	sdr_console_printf("NODSS_JSON=%s\n", json);
}

void app_main(void)
{
	esp_err_t err = nvs_flash_init();
	if (err == ESP_ERR_NVS_NO_FREE_PAGES || err == ESP_ERR_NVS_NEW_VERSION_FOUND) {
		(void)nvs_flash_erase();
		(void)nvs_flash_init();
	}
	sdr_os_init();
	if (esp_sdr_init() != 0) {
		sdr_console_printf("[NODSS] esp_sdr_init failed\n");
		return;
	}
	app_ctx_t ctx;
	ctx.ws = (nodss_ws_t *)psram_calloc(1U, sizeof(*ctx.ws));
	ctx.sum = (nodss_frame_summary_t *)psram_calloc(1U, sizeof(*ctx.sum));
	ctx.words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
	ctx.iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
	if (!ctx.ws || !ctx.sum || !ctx.words || !ctx.iq40) {
		sdr_console_printf("[NODSS] OOM\n");
		return;
	}
	nodss_ws_init(ctx.ws);
	sdr_console_printf("[NODSS] v" NODSS_VERSION " receive-only DSS analyzer ready\n");
	for (int i = 0; i < 3; i++) {
		run_dss_target(&ctx, &g_targets[i]);
	}
	sdr_console_printf("[NODSS] DONE\n");
}
