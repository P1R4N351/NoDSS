/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "nodss.h"
#include <assert.h>
#include <math.h>
#include <string.h>

int main(void)
{
	nodss_frame_summary_t summary = {0};
	summary.coexist.nr.ok = true;
	summary.coexist.nr.mib_ok = true;
	summary.coexist.nr.ss_sinr_db = NAN;
	summary.sf[5].ok = true;
	summary.sf[5].crs_sinr_sym0_db = INFINITY;
	char json[4096];
	const int n = nodss_format_json(&summary, json, sizeof(json));
	assert(n > 0 && (size_t)n == strlen(json));
	assert(strstr(json, "\"sinr_db\":null"));
	assert(strstr(json, "\"s0_db\":null"));
	assert(strstr(json, "\"d_cfo_hz\":null"));
	assert(strstr(json, "\"sfn_delta\":null"));
	assert(nodss_format_json(&summary, json, n) == -1);
	assert(nodss_format_json(&summary, json, n + 1) == n);
	return 0;
}
