/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Host CLI verifier for NoDSS v1.0.0: reads raw esp_sdr_rx 10-bit uint32_t IQ
 * capture files and emits strict RFC-8259 JSON. */
#include "nodss.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t *read_words(const char *path, int *n_out)
{
	FILE *fp = fopen(path, "rb");
	if (!fp) return NULL;
	if (fseek(fp, 0, SEEK_END) != 0) { (void)fclose(fp); return NULL; }
	const long sz = ftell(fp);
	if (sz <= 0 || (sz % 4L) != 0 || sz > 1024L * 1024L * 4L) {
		(void)fclose(fp);
		return NULL;
	}
	if (fseek(fp, 0, SEEK_SET) != 0) { (void)fclose(fp); return NULL; }
	const size_t n = (size_t)(sz / 4L);
	uint32_t *buf = (uint32_t *)malloc(n * sizeof(uint32_t));
	if (!buf) { (void)fclose(fp); return NULL; }
	if (fread(buf, sizeof(uint32_t), n, fp) != n) {
		free(buf);
		(void)fclose(fp);
		return NULL;
	}
	(void)fclose(fp);
	*n_out = (int)n;
	return buf;
}

static int run_coexist16(int argc, char **argv)
{
	if (argc < 5) return 2;
	int n = 0;
	uint32_t *words = read_words(argv[2], &n);
	if (!words) return 3;
	nodss_ws_t *ws = (nodss_ws_t *)calloc(1U, sizeof(*ws));
	nodss_frame_summary_t *sum = (nodss_frame_summary_t *)calloc(1U, sizeof(*sum));
	if (!ws || !sum) { free(sum); free(ws); free(words); return 4; }
	nodss_ws_init(ws);
	const uint32_t carrier_khz = (uint32_t)strtoul(argv[3], NULL, 10);
	const float nr_off_hz = (float)strtod(argv[4], NULL);
	(void)nodss_coexist_16m(words, n, carrier_khz, nr_off_hz, ws, &sum->coexist);
	nodss_summarize_frame(sum);
	char json[4096];
	const int written = nodss_format_json(sum, json, (int)sizeof(json));
	if (written >= 0) puts(json);
	free(sum); free(ws); free(words);
	return written >= 0 ? 0 : 5;
}

static int run_sf40(int argc, char **argv)
{
	if (argc < 10) return 2;
	int n = 0;
	uint32_t *words = read_words(argv[2], &n);
	if (!words) return 3;
	int16_t *iq = (int16_t *)malloc((size_t)n * 2U * sizeof(int16_t));
	nodss_ws_t *ws = (nodss_ws_t *)calloc(1U, sizeof(*ws));
	nodss_frame_summary_t *sum = (nodss_frame_summary_t *)calloc(1U, sizeof(*sum));
	if (!iq || !ws || !sum) { free(sum); free(ws); free(iq); free(words); return 4; }
	nodss_ws_init(ws);
	novsa_unpack_words(words, n, iq);
	novsa_cell_t lte;
	memset(&lte, 0, sizeof(lte));
	lte.ok = true;
	lte.mib_ok = true;
	const int sf = atoi(argv[3]);
	lte.pci = atoi(argv[4]);
	lte.nprb = atoi(argv[5]);
	lte.ports = atoi(argv[6]);
	lte.cfo_hz = (float)strtod(argv[7], NULL);
	const double lead_40m = strtod(argv[8], NULL);
	const float nr_off_hz = (float)strtod(argv[9], NULL);
	(void)nodss_analyze_sf_40m(ws, iq, n, &lte, sf, lead_40m, nr_off_hz, &sum->sf[sf & 15]);
	nodss_summarize_frame(sum);
	char json[4096];
	const int written = nodss_format_json(sum, json, (int)sizeof(json));
	if (written >= 0) puts(json);
	free(sum); free(ws); free(iq); free(words);
	return written >= 0 ? 0 : 5;
}

int main(int argc, char **argv)
{
	if (argc >= 2 && strcmp(argv[1], "--coexist16") == 0) return run_coexist16(argc, argv);
	if (argc >= 2 && strcmp(argv[1], "--sf40") == 0) return run_sf40(argc, argv);
	fprintf(stderr, "usage: nodss_verify --coexist16 <file> <carrier_khz> <nr_off_hz>\n");
	fprintf(stderr, "       nodss_verify --sf40 <file> <sf> <pci> <nprb> <ports> <cfo_hz> <lead_40m> <nr_off_hz>\n");
	return 2;
}
