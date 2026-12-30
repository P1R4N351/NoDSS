/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoDSS v1.1.0: 3-step NR PRACH ramp & PSRAM fallback planner (0 B .data/.bss). */
#include "nodss_ul_probe.h"

#include <errno.h>

int nodss_plan_nr_prach_ramp(const softsim_gate_t *g, uint32_t ul_khz,
			     bool has_flash_part, bool has_psram,
			     nodss_ul_plan_t *out)
{
	const int rc = softsim_gate_require_tx(g);
	if (rc != 0) return rc;
	if (!out || ul_khz == 0U) return -EINVAL;
	if (!has_flash_part && !has_psram) return -ENODEV;
	out->gains[0] = 12;
	out->gains[1] = 15;
	out->gains[2] = 17;
	out->ul_khz = ul_khz;
	out->steps = 3U;
	out->psram_prach_fallback = !has_flash_part;
	return 0;
}
